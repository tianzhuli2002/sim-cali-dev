#!/usr/bin/env python3
"""Generate small, ABI-faithful Zll compact-parent ROOT files for tests."""

from __future__ import annotations

import argparse
from array import array
from pathlib import Path
import sys

import yaml


REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = REPO_ROOT / "FastFramesConfig" / "ZllCalibration.yml"
PARENT_REGIONS = (
    "ZllCalibrationGN2FlipParent",
    "ZllCalibrationGN2FlipTruthParent",
)
SHARED_PARENT_REGIONS = (
    "ZllCalibrationTaggerReco",
    "ZllCalibrationTaggerTruth",
)
RAW_PARENT_REGIONS = (
    "ZllCalibrationTaggerRawReco",
    "ZllCalibrationTaggerRawTruth",
)
DIRECT_PARENT_REGIONS = (
    "Zll_basic_final_GN2DiagnosticsReco",
    "Zll_basic_final_GN2DiagnosticsTruth",
)
DIRECT_COMMON_PARENT_REGIONS = (
    "ZllCalibrationGN2NominalPtReco",
    "ZllCalibrationGN2NominalPtTruth",
)

DIRECT_PARENT_VARIABLES = (
    "jet1_SV_mass",
    "jet_Zll_probe_pt_interval",
    "jet_Zll_probe_GN2_pcbt_rank",
    "jet_Zll_probe_GN2_c_vs_light",
    "jet_Zll_probe_GN2_probability_status",
)

DIRECT_COMMON_PARENT_VARIABLES = (
    "jet1_SV_mass",
    "jet1_pt",
    "jet_Zll_probe_GN2_pcbt_rank",
    "jet_Zll_probe_GN2_c_vs_light",
    "jet_Zll_probe_GN2_probability_status",
)

SHARED_PARENT_VARIABLES = (
    "jet1_SV_mass",
    "jet1_pt",
    "jet_Zll_probe_GN2Flip_pcbt_rank",
    "jet_Zll_probe_GN2_pcbt_rank",
    "jet_Zll_probe_GN2_c_vs_light",
    "jet_Zll_probe_GN2_probability_status",
)

RAW_PARENT_VARIABLES = (
    "jet1_SV_mass",
    "jet1_pt",
    "jet_Zll_probe_GN2Flip_pcbt_rank",
    "jet_Zll_probe_GN2_pcbt_rank",
    "jet_Zll_probe_GN2_b_discriminant",
    "jet_Zll_probe_GN2_probability_status",
)


def _edges(binning: dict) -> tuple[float, ...]:
    if "bin_edges" in binning:
        return tuple(float(value) for value in binning["bin_edges"])
    low = float(binning["min"])
    high = float(binning["max"])
    count = int(binning["number_of_bins"])
    step = (high - low) / count
    return tuple(low + index * step for index in range(count + 1))


def parent_schema(config_path: Path = DEFAULT_CONFIG) -> dict[str, dict]:
    """Return the exact parent variable/binning definitions from FastFrames YAML."""
    data = yaml.safe_load(config_path.read_text())
    regions = {region["name"]: region for region in data["regions"]}
    result = {}
    for name in (
        PARENT_REGIONS + SHARED_PARENT_REGIONS + RAW_PARENT_REGIONS
        + DIRECT_PARENT_REGIONS + DIRECT_COMMON_PARENT_REGIONS
    ):
        region = regions.get(name)
        if region is None:
            raise RuntimeError(f"Missing authoritative Zll region {name} in {config_path}")
        histograms = region.get("histograms_nd", [])
        if name.startswith("Zll_basic_final_GN2Diagnostics"):
            requested = DIRECT_PARENT_VARIABLES
        elif name.startswith("ZllCalibrationGN2NominalPt"):
            requested = DIRECT_COMMON_PARENT_VARIABLES
        elif name == "ZllCalibrationTaggerReco":
            requested = SHARED_PARENT_VARIABLES
        elif name == "ZllCalibrationTaggerTruth":
            requested = SHARED_PARENT_VARIABLES + ("jet_Zll_probe_fit_flavour",)
        elif name == "ZllCalibrationTaggerRawReco":
            requested = RAW_PARENT_VARIABLES
        elif name == "ZllCalibrationTaggerRawTruth":
            requested = RAW_PARENT_VARIABLES + ("jet_Zll_probe_fit_flavour",)
        else:
            requested = None
        matches = [
            histogram for histogram in histograms
            if requested is None or tuple(histogram["variables"]) == requested
            or tuple(histogram["variables"]) == requested + ("jet_Zll_probe_fit_flavour",)
        ]
        if len(matches) != 1:
            raise RuntimeError(
                f"Expected one required compact histogram in {config_path}:{name}"
            )
        variables = tuple(matches[0]["variables"])
        definitions = {variable["name"]: variable for variable in region["variables"]}
        if not set(variables).issubset(definitions):
            raise RuntimeError(f"Parent variable mismatch in {config_path}:{name}")
        result[name] = {
            "variables": variables,
            "edges": tuple(_edges(definitions[variable]["binning"]) for variable in variables),
            "histogram": "hist_nd_" + "_vs_".join(variables) + "_" + name,
        }
    return result


def _make_parent(ROOT, name: str, definition: dict):
    edges = definition["edges"]
    counts = array("i", [len(axis_edges) - 1 for axis_edges in edges])
    lows = array("d", [axis_edges[0] for axis_edges in edges])
    highs = array("d", [axis_edges[-1] for axis_edges in edges])
    parent = ROOT.THnSparseD(definition["histogram"], definition["histogram"], len(edges), counts, lows, highs)
    for index, axis_edges in enumerate(edges):
        parent.GetAxis(index).Set(len(axis_edges) - 1, array("d", axis_edges))
        parent.GetAxis(index).SetTitle(definition["variables"][index])
    parent.Sumw2()
    return parent


def _fill_cell(parent, coordinates: array, seed: int) -> None:
    magnitude = 0.25 + 0.003 * (seed % 37)
    sign = -1.0 if seed % 5 == 0 else 1.0
    # Fill every populated cell with a non-unit signed weight.  Repeat a
    # deterministic subset as well, so both weighted Sumw2 and true repeated
    # fills are represented without making the full-eta fixture dominated by
    # Python-to-ROOT call overhead.
    parent.Fill(coordinates, sign * magnitude)
    if seed % 11 == 0:
        for factor in (-0.35, 0.12):
            parent.Fill(coordinates, sign * magnitude * factor)


def _bin_center(edges: tuple[float, ...], index: int) -> float:
    return 0.5 * (edges[index] + edges[index + 1])


def _fill_parent(parent, definition: dict, *, is_data: bool, full_eta: bool) -> None:
    edges = definition["edges"]
    sv_edges, pt_edges, eta_edges, rank_edges = edges[:4]
    has_flavour = len(edges) == 7
    if len(edges) not in (6, 7):
        raise RuntimeError("Expected current six/seven-axis GN2Flip parent")
    eta_indices = range(len(eta_edges) - 1) if full_eta else (0, 7, 24, 37, 49)
    eta_indices = tuple(index for index in eta_indices if index < len(eta_edges) - 1)
    if len(eta_indices) < 3:
        raise RuntimeError("Synthetic generator needs at least three eta bins")

    for sv_index in range(len(sv_edges) - 1):
        for pt_index in range(len(pt_edges) - 1):
            for eta_index in eta_indices:
                for rank_index in range(len(rank_edges) - 1):
                    values = [
                        _bin_center(sv_edges, sv_index),
                        _bin_center(pt_edges, pt_index),
                        _bin_center(eta_edges, eta_index),
                        _bin_center(rank_edges, rank_index),
                        0.5, 0,
                    ]
                    flavours = (None,) if not has_flavour else range(len(edges[6]) - 1)
                    for flavour_index in flavours:
                        coordinates = array("d", values)
                        if flavour_index is not None:
                            coordinates.append(_bin_center(edges[6], flavour_index))
                        seed = (
                            1_000_000 * sv_index
                            + 10_000 * pt_index
                            + 100 * eta_index
                            + 10 * rank_index
                            + (0 if flavour_index is None else flavour_index)
                        )
                        _fill_cell(parent, coordinates, seed)

    # Exercise the maintained exclusion of pT and PCBT flow cells.  These are
    # intentionally outside the analysis ranges and are never written to a
    # final child.  Truth-flavour flow is omitted because the current
    # inclusive parent oracle must close exactly to its three valid flavours.
    flow_eta = _bin_center(eta_edges, eta_indices[0])
    flow_sv = _bin_center(sv_edges, 0)
    for pt_value in (pt_edges[0] - 1.0, pt_edges[-1] + 1.0):
        coordinates = array("d", [flow_sv, pt_value, flow_eta, _bin_center(rank_edges, 0), 0.5, 0])
        if has_flavour:
            coordinates.append(_bin_center(edges[6], 0))
        _fill_cell(parent, coordinates, 900_000 + int(pt_value))
    for rank_value in (rank_edges[0] - 1.0, rank_edges[-1] + 1.0):
        coordinates = array("d", [flow_sv, _bin_center(pt_edges, 0), flow_eta, rank_value, 0.5, 0])
        if has_flavour:
            coordinates.append(_bin_center(edges[6], 0))
        _fill_cell(parent, coordinates, 910_000 + int(rank_value * 10))


def _fill_direct_parent(parent, definition: dict, *, is_data: bool) -> None:
    """Fill the nominal-rank direct parent, including score==1 and invalid."""
    edges = definition["edges"]
    sv_edges, pt_edges, rank_edges, score_edges, status_edges = edges[:5]
    has_flavour = len(edges) == 6
    if len(edges) not in (5, 6):
        raise RuntimeError("Expected five/six-axis direct GN2 parent")
    score_values = (0.5, 1.0)
    status_values = (0, 1)
    flavours = (None,) if not has_flavour else range(len(edges[5]) - 1)
    for sv_index in range(len(sv_edges) - 1):
        for pt_index in range(len(pt_edges) - 1):
            for rank_index in range(len(rank_edges) - 1):
                for score_value in score_values:
                    for status_value in status_values:
                        for flavour_index in flavours:
                            coordinates = array("d", [
                                _bin_center(sv_edges, sv_index),
                                _bin_center(pt_edges, pt_index),
                                _bin_center(rank_edges, rank_index),
                                score_value,
                                status_value,
                            ])
                            if flavour_index is not None:
                                coordinates.append(_bin_center(edges[5], flavour_index))
                            seed = (
                                1_000_000 * sv_index + 10_000 * pt_index
                                + 100 * rank_index + 10 * int(score_value * 10)
                                + status_value + (0 if flavour_index is None else flavour_index)
                            )
                            _fill_cell(parent, coordinates, seed)


def _fill_direct_common_parent(parent, definition: dict, *, is_data: bool) -> None:
    """Fill a compact continuous-pT direct parent for projection tests."""
    edges = definition["edges"]
    sv_edges, pt_edges, rank_edges, score_edges, status_edges = edges[:5]
    has_flavour = len(edges) == 6
    if len(edges) not in (5, 6):
        raise RuntimeError("Expected five/six-axis direct common-pT parent")
    # Populate every calibration pT and nominal PCBT bin while keeping the
    # fixture small: two score states and two validity states are sufficient to
    # exercise the terminal score and invalid routing.  Multiple SV bins retain
    # a non-trivial mSV shape for exact Sumw/Sumw2 checks.
    flavours = (None,) if not has_flavour else range(len(edges[5]) - 1)
    for sv_index in range(min(3, len(sv_edges) - 1)):
        for pt_index in range(len(pt_edges) - 1):
            for rank_index in range(len(rank_edges) - 1):
                for score_value in (0.5, 1.0):
                    for status_value in (0, 1):
                        for flavour_index in flavours:
                            coordinates = array("d", [
                                _bin_center(sv_edges, sv_index),
                                _bin_center(pt_edges, pt_index),
                                _bin_center(rank_edges, rank_index),
                                score_value,
                                status_value,
                            ])
                            if flavour_index is not None:
                                coordinates.append(_bin_center(edges[5], flavour_index))
                            seed = (
                                2_000_000 * sv_index + 10_000 * pt_index
                                + 100 * rank_index + 10 * int(score_value * 10)
                                + status_value + (0 if flavour_index is None else flavour_index)
                            )
                            _fill_cell(parent, coordinates, seed)


def _fill_shared_parent(parent, definition: dict, *, is_data: bool) -> None:
    """Fill the current six/seven-axis shared Zll parent.

    The raw-b coordinate is intentionally not part of this parent.  Keeping
    it in a separate synthetic parent mirrors the FastFrames ABI and prevents
    a test fixture from accidentally validating a projection that the
    production input cannot perform.
    """
    edges = definition["edges"]
    if len(edges) not in (6, 7):
        raise RuntimeError("Expected six/seven-axis shared Zll parent")
    sv_edges, pt_edges = edges[:2]
    flip_edges, nominal_edges, score_edges, status_edges = edges[2:6]
    has_flavour = len(edges) == 7
    # The legacy parent fixture populates these five eta representatives.  A
    # shared parent has no eta axis, so reproduce the marginal by filling the
    # same cell once per representative with the legacy seed.  This preserves
    # both Sumw and Sumw2 for the ordinary GN2Flip regression oracle.
    eta_indices = (0, 7, 24, 37, 49)

    for sv_index in range(len(sv_edges) - 1):
        for pt_index in range(len(pt_edges) - 1):
            for rank_index in range(len(flip_edges) - 1):
                for eta_index in eta_indices:
                    nominal_index = (rank_index + sv_index + eta_index) % (len(nominal_edges) - 1)
                    score_value = 1.0 if (sv_index + pt_index + rank_index) % 7 == 0 else 0.5
                    status_value = 1 if (sv_index + pt_index + eta_index + rank_index) % 13 == 0 else 0
                    values = [
                        _bin_center(sv_edges, sv_index),
                        _bin_center(pt_edges, pt_index),
                        _bin_center(flip_edges, rank_index),
                        _bin_center(nominal_edges, nominal_index),
                        score_value,
                        status_value,
                    ]
                    flavours = (None,) if not has_flavour else range(len(edges[6]) - 1)
                    for flavour_index in flavours:
                        coordinates = array("d", values)
                        if flavour_index is not None:
                            coordinates.append(_bin_center(edges[6], flavour_index))
                        seed = (
                            1_000_000 * sv_index + 10_000 * pt_index
                            + 100 * eta_index + 10 * rank_index
                            + (0 if flavour_index is None else flavour_index)
                        )
                        _fill_cell(parent, coordinates, seed)

    # Keep explicit pT/rank flow cells.  Downstream projection excludes these
    # cells and therefore tests under/overflow handling independently.
    flow_sv = _bin_center(sv_edges, 0)
    for pt_value in (pt_edges[0] - 1.0, pt_edges[-1] + 1.0):
        coordinates = array("d", [
            flow_sv, pt_value, _bin_center(flip_edges, 0),
            _bin_center(nominal_edges, 0), 0.5, 0,
        ])
        if has_flavour:
            coordinates.append(_bin_center(edges[6], 0))
        _fill_cell(parent, coordinates, 900_000 + int(pt_value))
    for rank_value in (flip_edges[0] - 1.0, flip_edges[-1] + 1.0):
        coordinates = array("d", [
            flow_sv, _bin_center(pt_edges, 0), rank_value,
            _bin_center(nominal_edges, 0), 0.5, 0,
        ])
        if has_flavour:
            coordinates.append(_bin_center(edges[6], 0))
        _fill_cell(parent, coordinates, 910_000 + int(rank_value * 10))


def _fill_raw_parent(parent, definition: dict, *, is_data: bool) -> None:
    """Fill the current six/seven-axis raw-GN2 Zll parent."""
    edges = definition["edges"]
    if len(edges) not in (6, 7):
        raise RuntimeError("Expected six/seven-axis raw Zll parent")
    sv_edges, pt_edges = edges[:2]
    flip_edges, nominal_edges, raw_edges, status_edges = edges[2:6]
    has_flavour = len(edges) == 7
    eta_indices = (0, 7, 24, 37, 49)
    for sv_index in range(len(sv_edges) - 1):
        for pt_index in range(len(pt_edges) - 1):
            for rank_index in range(len(flip_edges) - 1):
                for eta_index in eta_indices:
                    nominal_index = (rank_index + sv_index + eta_index) % (len(nominal_edges) - 1)
                    raw_value = 3.6 if rank_index == len(flip_edges) - 2 else 0.0
                    status_value = 1 if (sv_index + pt_index + eta_index + rank_index) % 13 == 0 else 0
                    values = [
                        _bin_center(sv_edges, sv_index),
                        _bin_center(pt_edges, pt_index),
                        _bin_center(flip_edges, rank_index),
                        _bin_center(nominal_edges, nominal_index),
                        raw_value,
                        status_value,
                    ]
                    flavours = (None,) if not has_flavour else range(len(edges[6]) - 1)
                    for flavour_index in flavours:
                        coordinates = array("d", values)
                        if flavour_index is not None:
                            coordinates.append(_bin_center(edges[6], flavour_index))
                        seed = (
                            1_000_000 * sv_index + 10_000 * pt_index
                            + 100 * eta_index + 10 * rank_index
                            + (0 if flavour_index is None else flavour_index)
                        )
                        _fill_cell(parent, coordinates, seed)


def generate(output: Path, *, config_path: Path = DEFAULT_CONFIG, is_data: bool = False,
             full_eta: bool = False) -> dict:
    import ROOT

    schema = parent_schema(config_path)
    requested = (
        (
            "ZllCalibrationGN2FlipParent",
            "ZllCalibrationTaggerReco",
            "ZllCalibrationTaggerRawReco",
            "Zll_basic_final_GN2DiagnosticsReco",
            "ZllCalibrationGN2NominalPtReco",
        )
        if is_data
        else (
            PARENT_REGIONS + SHARED_PARENT_REGIONS + RAW_PARENT_REGIONS
            + DIRECT_PARENT_REGIONS + DIRECT_COMMON_PARENT_REGIONS
        )
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    root_file = ROOT.TFile.Open(str(output), "RECREATE")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot create synthetic ROOT file {output}")
    try:
        nosys = root_file.mkdir("NOSYS")
        for region in requested:
            directory = nosys.mkdir(region)
            definition = schema[region]
            parent = _make_parent(ROOT, region, definition)
            if region.startswith("ZllCalibrationTaggerRaw"):
                _fill_raw_parent(parent, definition, is_data=is_data)
            elif region.startswith("ZllCalibrationTagger"):
                _fill_shared_parent(parent, definition, is_data=is_data)
            elif region.startswith("Zll_basic_final_GN2Diagnostics"):
                _fill_direct_parent(parent, definition, is_data=is_data)
            elif region.startswith("ZllCalibrationGN2NominalPt"):
                _fill_direct_common_parent(parent, definition, is_data=is_data)
            else:
                _fill_parent(parent, definition, is_data=is_data, full_eta=full_eta)
            directory.cd()
            if parent.Write(definition["histogram"]) <= 0:
                raise RuntimeError(f"Failed to write synthetic parent {region}")
        root_file.Write()
    finally:
        root_file.Close()
    return {"output": str(output), "regions": list(requested), "full_eta": full_eta}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--data", action="store_true")
    parser.add_argument("--full-eta", action="store_true")
    args = parser.parse_args(argv)
    print(generate(args.output, config_path=args.config, is_data=args.data, full_eta=args.full_eta))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
