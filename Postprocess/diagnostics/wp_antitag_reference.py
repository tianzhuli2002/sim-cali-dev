"""Read the independent discrete-rank W-jet anti-tag reference parent."""

from __future__ import annotations

from array import array
import math
from pathlib import Path


REGION = "Electron_basic_final_HyPER_B_WVetoDiagnostics"
PARENT = (
    "hist_nd_jet_bLep_HyPER_pt_vs_max_W_HyPER_GN2_WP_rank_vs_"
    "jet_bLep_HyPER_Flavour_vs_jet_W1_HyPER_Flavour_vs_"
    "jet_W2_HyPER_Flavour_Electron_basic_final_HyPER_B_WVetoDiagnostics"
)
WP_HIGHEST_RANK = {"base": 3, "WP90": 0, "WP85": 1, "WP77": 2}


def flavour(code: int) -> str:
    return "b" if code == 5 else "c" if code == 4 else "l"


def read_rank_totals(
    path: Path,
    pt_edges: tuple[float, ...],
) -> tuple[dict[tuple[str, str, str, str], tuple[float, float]], float]:
    """Return weighted rank selections keyed by WP, pT, probe and W truth pair."""
    import ROOT

    source = ROOT.TFile.Open(str(path), "READ")
    if not source or source.IsZombie():
        raise RuntimeError(f"Cannot open rank-reference input: {path}")
    key = f"NOSYS/{REGION}/{PARENT}"
    parent = source.Get(key)
    if not parent or not parent.InheritsFrom("THnBase") or parent.GetNdimensions() != 5:
        source.Close()
        raise RuntimeError(f"Missing five-dimensional THnSparseD {key} in {path}")
    rank_axis = parent.GetAxis(1)
    if (rank_axis.GetNbins(), rank_axis.GetXmin(), rank_axis.GetXmax()) != (5, -1.5, 3.5):
        parent.Delete()
        source.Close()
        raise RuntimeError(f"Unexpected fixed-WP rank axis in {path}:{key}")

    axis_edges = {
        float(parent.GetAxis(0).GetBinLowEdge(index))
        for index in range(1, parent.GetAxis(0).GetNbins() + 1)
    }
    axis_edges.add(float(parent.GetAxis(0).GetBinUpEdge(parent.GetAxis(0).GetNbins())))
    missing = [edge for edge in pt_edges if edge not in axis_edges]
    if missing:
        parent.Delete()
        source.Close()
        raise RuntimeError(f"Probe-pT edges {missing} are not exact edges in {path}:{key}")

    intervals = tuple(
        (low, high, f"{low:g}-{high:g}")
        for low, high in zip(pt_edges, pt_edges[1:])
    )
    totals: dict[tuple[str, str, str, str], list[float]] = {}
    coordinates = array("i", [0] * 5)
    invalid = 0.0
    try:
        for linear in range(int(parent.GetNbins())):
            weight = float(parent.GetBinContent(linear, coordinates))
            error2 = float(parent.GetBinError2(linear))
            if not math.isfinite(weight) or not math.isfinite(error2) or error2 < 0:
                raise RuntimeError(f"Non-finite sparse bin {linear} in {path}:{key}")
            pt_low = float(parent.GetAxis(0).GetBinLowEdge(coordinates[0]))
            pt_high = float(parent.GetAxis(0).GetBinUpEdge(coordinates[0]))
            rank = round(float(parent.GetAxis(1).GetBinCenter(coordinates[1])))
            if rank < 0:
                invalid += weight
                continue
            pt_labels = [
                label for low, high, label in intervals
                if low <= pt_low and pt_high <= high
            ]
            if pt_labels:
                pt_labels.append("inclusive")
            probe = flavour(round(parent.GetAxis(2).GetBinCenter(coordinates[2])))
            pair = flavour(round(parent.GetAxis(3).GetBinCenter(coordinates[3]))) + flavour(
                round(parent.GetAxis(4).GetBinCenter(coordinates[4]))
            )
            for pt_label in pt_labels:
                for wp, highest in WP_HIGHEST_RANK.items():
                    if rank > highest:
                        continue
                    values = totals.setdefault((wp, pt_label, probe, pair), [0.0, 0.0])
                    values[0] += weight
                    values[1] += error2
    finally:
        parent.Delete()
        source.Close()
    return {key: (value[0], value[1]) for key, value in totals.items()}, invalid


def summed_rank_total(
    totals: dict[tuple[str, str, str, str], tuple[float, float]],
    wp: str,
    pt_label: str,
    *,
    probe: str | None = None,
    pair: str | None = None,
) -> tuple[float, float]:
    selected = [
        value
        for (candidate_wp, candidate_pt, candidate_probe, candidate_pair), value in totals.items()
        if candidate_wp == wp
        and candidate_pt == pt_label
        and (probe is None or candidate_probe == probe)
        and (pair is None or candidate_pair == pair)
    ]
    return sum(value[0] for value in selected), sum(value[1] for value in selected)
