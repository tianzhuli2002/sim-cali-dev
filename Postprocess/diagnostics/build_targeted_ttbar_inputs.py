"""Build small standalone-study ROOT fragments from maintained compact parents.

This is intentionally a narrow helper for the controlled ttbar comparisons.
It projects one W pT cell or one electron pT cell per process invocation, which
keeps ROOT's THnSparse projection memory bounded, then merges the validated
fragments into a copy of the existing split file.
"""

from __future__ import annotations

import argparse
from pathlib import Path


PT_EDGES = (20, 40, 60, 140, 400)
RAW_PAIRS = ("65x100", "100x65", "65x90", "90x65")


def _is_data(path: Path) -> bool:
    return path.name == "data_run3.root"


def _root_copy(source, destination, name: str, target_directory) -> None:
    obj = source.ReadObj()
    try:
        if target_directory.GetKey(name):
            raise RuntimeError(f"Duplicate fragment object {target_directory.GetPath()}/{name}")
        target_directory.cd()
        obj.SetDirectory(0)
        if obj.Write(name) <= 0:
            raise RuntimeError(f"Failed to merge fragment object {target_directory.GetPath()}/{name}")
    finally:
        obj.Delete()


def merge_fragment(base: Path, fragment: Path) -> None:
    import ROOT

    destination = ROOT.TFile.Open(str(base), "UPDATE")
    source = ROOT.TFile.Open(str(fragment), "READ")
    if not destination or destination.IsZombie() or not source or source.IsZombie():
        raise RuntimeError(f"Cannot open merge inputs: {base}, {fragment}")
    try:
        source_split = source.GetDirectory("pTSplits")
        destination_split = destination.GetDirectory("pTSplits") or destination.mkdir("pTSplits")
        if not source_split:
            raise RuntimeError(f"Fragment has no pTSplits directory: {fragment}")
        for region_key in source_split.GetListOfKeys() or []:
            region_name = str(region_key.GetName())
            source_region = source_split.GetDirectory(region_name)
            destination_region = destination_split.GetDirectory(region_name)
            # PyROOT can return a null TDirectory proxy which is not the
            # Python singleton ``None``.  Treat both forms as missing.
            if not destination_region:
                destination_region = destination_split.mkdir(region_name)
            for key in source_region.GetListOfKeys() or []:
                _root_copy(key, destination_region, str(key.GetName()), destination_region)
        destination.Write()
    finally:
        source.Close()
        destination.Close()


def project_raw(source_path: Path, fragment_path: Path, low1: int, high1: int,
                low2: int, high2: int, pairs=RAW_PAIRS) -> None:
    # Keep every fragment to one explicitly selected W1/W2 cell.  The
    # maintained all-cell helper retains too much THnSparse state for this
    # source under the current ROOT release; the cell-wise path is exact and
    # is merged only after the fragment closes cleanly.
    project_raw_cell(source_path, fragment_path, low1, high1, low2, high2, pairs)


def project_raw_cell(source_path: Path, fragment_path: Path, low1: int, high1: int,
                     low2: int, high2: int, pairs=RAW_PAIRS) -> None:
    import ROOT
    from projection_core import _reset, _score_state, _value, _value_bin, _write_histogram
    from ttbar_projection import (
        GN2_OUTPUT_STATE,
        PCBT_RANK,
        W_CHARM_VARIABLES,
        W_FLAVOURS,
        _read_parent,
        _ttbar_w_auxiliary_reduced_parent,
    )

    is_data = _is_data(source_path)
    region = "MuonCalibrationRawGN2Parent" if is_data else "MuonCalibrationRawGN2TruthParent"
    variables = W_CHARM_VARIABLES + (() if is_data else ("jet_W_HyPER_ordered_fit_flavour",))
    source = ROOT.TFile.Open(str(source_path), "READ")
    fragment = ROOT.TFile.Open(str(fragment_path), "RECREATE")
    if not source or source.IsZombie() or not fragment or fragment.IsZombie():
        raise RuntimeError(f"Cannot open raw-cell input/output: {source_path}, {fragment_path}")
    parent = _read_parent(source, region, variables)
    try:
        reduced, axes = _ttbar_w_auxiliary_reduced_parent(
            parent, low1, high1, low2, high2, is_data,
            tuple(pair.split("x") for pair in pairs), ()
        )
        try:
            flavours = ((None, None),) if is_data else ((None, None), *tuple(enumerate(W_FLAVOURS)))
            for wp1, wp2 in (tuple(pair.split("x")) for pair in pairs):
                score_axis = "w1_raw" if wp1 == "65" else "w2_raw"
                for flavour_code, flavour in flavours:
                    for state in ("GN2lt6", "GN2ge6"):
                        _reset(reduced)
                        _value(reduced.GetAxis(axes["rank1"]), PCBT_RANK[wp1])
                        _value(reduced.GetAxis(axes["rank2"]), PCBT_RANK[wp2])
                        if flavour_code is not None:
                            _value(reduced.GetAxis(axes["flavour"]), flavour_code)
                        _score_state(reduced.GetAxis(axes[score_axis]), state)
                        suffix = "" if flavour is None else f"_{flavour}"
                        child = f"Muon_basic_final_HyPER_B_PCBTWP{wp1}_PCBTWP{wp2}{suffix}"
                        name = (
                            f"average_SV_mass_Wjets_HyPER_ptW1_{low1:g}to{high1:g}"
                            f"_ptW2_{low2:g}to{high2:g}_{GN2_OUTPUT_STATE[state]}_{child}"
                        )
                        _write_histogram(fragment, "pTSplits", child, name, reduced.Projection(axes["sv"]))
        finally:
            reduced.Delete()
        fragment.Write()
    finally:
        parent.Delete()
        fragment.Close()
        source.Close()


def project_blep_partition(source_path: Path, fragment_path: Path, low: int, high: int) -> None:
    import ROOT
    from postprocess_context import BlepScoreSplit
    from ttbar_projection import _ttbar_blep_score, _ttbar_electron

    source = ROOT.TFile.Open(str(source_path), "READ")
    fragment = ROOT.TFile.Open(str(fragment_path), "RECREATE")
    if not source or source.IsZombie() or not fragment or fragment.IsZombie():
        raise RuntimeError(f"Cannot open bLep projection input/output: {source_path}, {fragment_path}")
    try:
        _ttbar_electron(
            source, fragment, (low, high), _is_data(source_path),
            selection_tokens=("base",), wmax_partitions=(("90",),),
        )
        _ttbar_blep_score(
            source, fragment, (low, high), _is_data(source_path),
            score_splits=(BlepScoreSplit(
                "cvsb", "cvsb", "base", ("90",), "binary", (0.70,), "separate"
            ),),
            wmax_partitions=(("90",),),
        )
        fragment.Write()
    finally:
        fragment.Close()
        source.Close()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("raw", "raw-cell", "blep-partition", "merge"))
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--fragment", type=Path)
    parser.add_argument("--low1", type=int)
    parser.add_argument("--high1", type=int)
    parser.add_argument("--low2", type=int)
    parser.add_argument("--high2", type=int)
    parser.add_argument("--low", type=int)
    parser.add_argument("--high", type=int)
    parser.add_argument(
        "--pairs", nargs="+", choices=RAW_PAIRS, default=RAW_PAIRS,
        help="ordered raw-GN2 parent pairs to project (default: all supported pairs)",
    )
    args = parser.parse_args()
    if args.mode == "merge":
        if not args.fragment:
            parser.error("merge requires --fragment")
        merge_fragment(args.output, args.fragment)
    elif args.mode == "raw-cell":
        required = (args.fragment, args.low1, args.high1, args.low2, args.high2)
        if any(value is None for value in required):
            parser.error("raw-cell requires --fragment and all four pT bounds")
        project_raw_cell(
            args.source, args.fragment, args.low1, args.high1, args.low2, args.high2,
            args.pairs,
        )
    elif args.mode == "raw":
        required = (args.fragment, args.low1, args.high1, args.low2, args.high2)
        if any(value is None for value in required):
            parser.error("raw requires --fragment and all four pT bounds")
        project_raw(
            args.source, args.fragment, args.low1, args.high1, args.low2, args.high2,
            args.pairs,
        )
    else:
        if not args.fragment or args.low is None or args.high is None:
            parser.error("blep-partition requires --fragment, --low and --high")
        project_blep_partition(args.source, args.fragment, args.low, args.high)


if __name__ == "__main__":
    main()
