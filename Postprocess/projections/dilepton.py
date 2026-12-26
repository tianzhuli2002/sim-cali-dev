"""tt dilepton b probes: the two probe parents summed, split in pT, PCBT, flavour and (100-90) m_lb.

The m_lb of a dilepton probe is the smaller of the two invariant masses of the jet and a lepton.
"""

from __future__ import annotations

from projections.core import (
    _assert_equal,
    _output_snapshot,
    _range,
    _read_parent,
    _reset,
    _snapshot,
    _sum_snapshots,
    _validate_flavours,
    _value,
    _value_bin,
    _write_histogram,
)

PCBT_RANK = {"100": 1, "90": 2, "85": 3, "77": 4, "70": 5, "65": 6}
FLAVOURS = ("l", "c", "b")                       # truth-axis order
MLB_BINS = ((0.0, 150.0, "0to150"), (150.0, None, "150toinf"))       # 100-90 only
AXIS = {"sv": 0, "pt": 1, "rank": 2, "mlb": 3, "flavour": 4}


def _read_probes(source, is_data: bool):
    """The parents of probe 1 and probe 2."""
    variables = ("jet_dilepton_SV_mass", "jet_dilepton_pt", "jet_dilepton_GN2_quantile", "dilepton_m_lj")
    if not is_data:
        variables += ("jet_dilepton_fit_flavour",)
    suffix = "Parent" if is_data else "TruthParent"
    return [_read_parent(source, f"DileptonProbe{n}{suffix}", variables) for n in (1, 2)]


def _flavours(is_data: bool):
    return ((None, None),) if is_data else ((None, None), *enumerate(FLAVOURS))


def _select(parent, low, high, wp, flavour_code, mlb, is_data: bool):
    """SV-mass projection of one pT bin, PCBT interval, flavour and m_lb range (None: all)."""
    _reset(parent)
    _range(parent.GetAxis(AXIS["pt"]), low, high)
    _value(parent.GetAxis(AXIS["rank"]), PCBT_RANK[wp])
    if flavour_code is not None:
        _value(parent.GetAxis(AXIS["flavour"]), flavour_code)
    elif not is_data:
        axis = parent.GetAxis(AXIS["flavour"])
        axis.SetRange(_value_bin(axis, 0), _value_bin(axis, 2))
    if mlb is not None:
        _range(parent.GetAxis(AXIS["mlb"]), mlb[0], mlb[1])
    histogram = parent.Projection(AXIS["sv"], "E")
    histogram.SetDirectory(0)
    _reset(parent)
    return histogram


def _children(wp):
    """(histogram-name part, m_lb range) of one PCBT interval: the parent, and the m_lb children of 100-90."""
    return (("", None), *((f"_mLB_{label}", (low, high)) for low, high, label in MLB_BINS if wp == "100"))


def project_dilepton(source, destination, edges, is_data: bool) -> int:
    parents = _read_probes(source, is_data)
    summed = parents[0]
    summed.Add(parents[1])
    written = 0
    for low, high in zip(edges, edges[1:]):
        for wp in PCBT_RANK:
            for flavour_code, flavour in _flavours(is_data):
                region = f"Dilepton_passPCBTWP{wp}" + ("" if flavour is None else f"_{flavour}")
                for part, mlb in _children(wp):
                    name = f"jet_dilepton_SV_mass_pt{low:g}to{high:g}{part}_{region}"
                    _write_histogram(destination, "pTSplits", region, name,
                                     _select(summed, low, high, wp, flavour_code, mlb, is_data))
                    written += 1
    return written


def validate_dilepton(source, output, edges, is_data: bool) -> dict[str, int]:
    """Every histogram against the two probe parents projected separately, and the flavour, m_lb and parent closures."""
    parents = _read_probes(source, is_data)
    checks = 0
    for low, high in zip(edges, edges[1:]):
        everything = []                          # the saved PCBT x flavour split of this pT bin
        for wp in PCBT_RANK:
            for flavour_code, flavour in _flavours(is_data):
                region = f"Dilepton_passPCBTWP{wp}" + ("" if flavour is None else f"_{flavour}")
                saved = {}
                for part, mlb in _children(wp):
                    name = f"jet_dilepton_SV_mass_pt{low:g}to{high:g}{part}_{region}"
                    expected = []
                    for parent in parents:
                        histogram = _select(parent, low, high, wp, flavour_code, mlb, is_data)
                        expected.append(_snapshot(histogram))
                        histogram.Delete()
                    saved[part] = _output_snapshot(output, region, name)
                    _assert_equal(_sum_snapshots(expected), saved[part], f"dilepton source projection {name}")
                    checks += 1
                if wp == "100":
                    _assert_equal(saved[""], _sum_snapshots([saved[f"_mLB_{label}"] for *_, label in MLB_BINS]),
                                  f"dilepton m_lb closure {region} pT {low:g}-{high:g}")
                    checks += 1
                if flavour is not None or is_data:
                    everything.append(saved[""])
            if not is_data:
                region = f"Dilepton_passPCBTWP{wp}"
                _validate_flavours(output, region, f"jet_dilepton_SV_mass_pt{low:g}to{high:g}_{region}", FLAVOURS)
                checks += 1
        inclusive = []                           # the parents restricted in pT only
        for parent in parents:
            _range(parent.GetAxis(AXIS["pt"]), low, high)
            histogram = parent.Projection(AXIS["sv"], "E")
            inclusive.append(_snapshot(histogram))
            histogram.Delete()
            _reset(parent)
        _assert_equal(_sum_snapshots(inclusive), _sum_snapshots(everything),
                      f"dilepton PCBT x flavour closure to the parents, pT {low:g}-{high:g}")
        checks += 1
    return {"closure_checks": checks}
