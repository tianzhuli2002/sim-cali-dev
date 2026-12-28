"""W+c probes: the soft-muon jet of WcParent (data) or WcTruthParent (MC) after the event selection of
projections.wc.selection, split in lepton x soft-muon charge (OS, SS), pT, PCBT interval and flavour (cc: double charm; c: single charm only). The electron and
muon channels are summed.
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
FLAVOURS = ("l", "c", "b", "cc")                 # truth-category order
SIGNS = {"OS": 1, "SS": -1}
VARIABLES = ("Wc_probe_SV_mass", "Wc_probe_pt", "Wc_probe_GN2_pcbt_rank", "Wc_probe_GN2_c_vs_light", "Wc_sign",
             "Wc_channel", "Wc_mT", "Wc_MET", "Wc_njets_axis", "Wc_nother_tag85_axis")
TRUTH_VARIABLES = ("Wc_probe_truth_category", "Wc_softmu_origin")
AXIS = {"sv": 0, "pt": 1, "rank": 2, "sign": 4, "mt": 6, "njets": 8, "ntag": 9, "flavour": 10}


def _read(source, is_data: bool):
    if is_data:
        return _read_parent(source, "WcParent", VARIABLES)
    return _read_parent(source, "WcTruthParent", VARIABLES + TRUTH_VARIABLES)


def _flavours(is_data: bool):
    return ((None, None),) if is_data else ((None, None), *enumerate(FLAVOURS))


def _restrict(parent, selection, low, high, sign):
    """The event selection, one probe-pT bin and one charge sign."""
    if low < selection["high_pt"] < high:
        raise RuntimeError(f"Wc pT bin {low:g}-{high:g} straddles selection.high_pt {selection['high_pt']:g}")
    max_jets = selection["max_jets_high_pt"] if low >= selection["high_pt"] else selection["max_jets"]
    _reset(parent)
    _range(parent.GetAxis(AXIS["pt"]), low, high)
    _value(parent.GetAxis(AXIS["sign"]), SIGNS[sign])
    _range(parent.GetAxis(AXIS["mt"]), selection["mt_min"], None)
    _range(parent.GetAxis(AXIS["njets"]), 0.5, max_jets + 0.5)
    if selection["veto_other_tags"]:
        _value(parent.GetAxis(AXIS["ntag"]), 0)


def _projection(parent):
    """SV-mass projection; the overflow is added to the last bin, so that no jet leaves the fitted range when the
    last [regions.wc] sv_mass_edges is the upper edge of the parent axis."""
    histogram = parent.Projection(AXIS["sv"], "E")
    histogram.SetDirectory(0)
    last = histogram.GetNbinsX()
    histogram.SetBinContent(last, histogram.GetBinContent(last) + histogram.GetBinContent(last + 1))
    histogram.SetBinError(last, (histogram.GetBinError(last) ** 2 + histogram.GetBinError(last + 1) ** 2) ** 0.5)
    histogram.SetBinContent(last + 1, 0.0)
    histogram.SetBinError(last + 1, 0.0)
    return histogram


def _select(parent, selection, low, high, sign, wp, flavour_code, is_data: bool):
    """SV-mass projection of one charge sign, pT bin, PCBT interval and flavour (None: all)."""
    _restrict(parent, selection, low, high, sign)
    _value(parent.GetAxis(AXIS["rank"]), PCBT_RANK[wp])
    if flavour_code is not None:
        _value(parent.GetAxis(AXIS["flavour"]), flavour_code)
    elif not is_data:
        axis = parent.GetAxis(AXIS["flavour"])
        axis.SetRange(_value_bin(axis, 0), _value_bin(axis, len(FLAVOURS) - 1))
    histogram = _projection(parent)
    _reset(parent)
    return histogram


def _names(sign, wp, flavour, low, high):
    region = f"Wc_{sign}_passPCBTWP{wp}" + ("" if flavour is None else f"_{flavour}")
    return region, f"jet_Wc_SV_mass_pt{low:g}to{high:g}_{region}"


def project_wc(source, destination, edges, selection, is_data: bool) -> int:
    parent = _read(source, is_data)
    written = 0
    for sign in SIGNS:
        for low, high in zip(edges, edges[1:]):
            for wp in PCBT_RANK:
                for flavour_code, flavour in _flavours(is_data):
                    region, name = _names(sign, wp, flavour, low, high)
                    _write_histogram(destination, "pTSplits", region, name,
                                     _select(parent, selection, low, high, sign, wp, flavour_code, is_data))
                    written += 1
    return written


def validate_wc(source, output, edges, selection, is_data: bool) -> dict[str, int]:
    """Every histogram against the parent projected again, the flavour closure, and the sum over PCBT intervals and
    flavours against the parent after the same selection (no restriction in rank or flavour)."""
    parent = _read(source, is_data)
    checks = 0
    for sign in SIGNS:
        for low, high in zip(edges, edges[1:]):
            everything = []
            for wp in PCBT_RANK:
                for flavour_code, flavour in _flavours(is_data):
                    region, name = _names(sign, wp, flavour, low, high)
                    expected = _select(parent, selection, low, high, sign, wp, flavour_code, is_data)
                    saved = _output_snapshot(output, region, name)
                    _assert_equal(_snapshot(expected), saved, f"Wc source projection {name}")
                    expected.Delete()
                    checks += 1
                    if flavour is not None or is_data:
                        everything.append(saved)
                if not is_data:
                    region, name = _names(sign, wp, None, low, high)
                    _validate_flavours(output, region, name, FLAVOURS)
                    checks += 1
            _restrict(parent, selection, low, high, sign)
            inclusive = _projection(parent)
            _reset(parent)
            _assert_equal(_snapshot(inclusive), _sum_snapshots(everything),
                          f"Wc PCBT x flavour closure to the parent, {sign} pT {low:g}-{high:g}")
            inclusive.Delete()
            checks += 1
    return {"closure_checks": checks}
