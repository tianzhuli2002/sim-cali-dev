"""W+c probes: the soft-muon jet of WcParent (data) or WcTruthParent (MC) after the event selection of
projections.wc.selection, split in lepton x soft-muon charge (OS, SS), lepton (el, mu), region (SR, CR), pT, PCBT
interval and flavour (l: light and tau; c: single charm; b; cc: double charm; p: light label with a prompt soft muon).

Signal region (SR): no other jet of PCBT rank >= veto_rank. Control region (CR): at least one other jet of rank >=
control_rank. Both: mT > mt_min and at most max_jets jets. Nothing cuts on the probe's own tag.

projections.wc.generator_factors: the simulation of one generator with the PCBT efficiencies of another
(write_factor_product).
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
TAGGED = ("90", "85", "77", "70", "65")          # order of the factor lists: 90-85, 85-77, 77-70, 70-65, 65-0
FLAVOURS = ("l", "c", "b", "cc", "p")            # truth-category order
FACTOR_FLAVOUR = {"l": "l", "c": "c", "b": "b", "cc": "c", "p": None}     # p: unchanged (negligible in W+jets)
SIGNS = {"OS": 1, "SS": -1}
LEPTONS = {"el": 0, "mu": 1}
REGIONS = ("SR", "CR")
VARIABLES = ("Wc_probe_SV_mass", "Wc_probe_pt", "Wc_probe_GN2_pcbt_rank", "Wc_sign", "Wc_channel", "Wc_mT", "Wc_MET",
             "Wc_njets_axis", "Wc_max_other_rank")
TRUTH_VARIABLES = ("Wc_probe_truth_category", "Wc_softmu_origin")
AXIS = {"sv": 0, "pt": 1, "rank": 2, "sign": 3, "lepton": 4, "mt": 5, "njets": 7, "other": 8, "flavour": 9}


def _read(source, is_data: bool):
    if is_data:
        return _read_parent(source, "WcParent", VARIABLES)
    return _read_parent(source, "WcTruthParent", VARIABLES + TRUTH_VARIABLES)


def _flavours(is_data: bool):
    return ((None, None),) if is_data else ((None, None), *enumerate(FLAVOURS))


def _channels(edges):
    """Every (sign, lepton, region, pT low, pT high)."""
    return [(sign, lepton, region, low, high) for sign in SIGNS for lepton in LEPTONS for region in REGIONS
            for low, high in zip(edges, edges[1:])]


def _restrict(parent, selection, sign, lepton, region, low, high):
    """The event selection of one charge sign, lepton, region and probe-pT bin."""
    _reset(parent)
    _range(parent.GetAxis(AXIS["pt"]), low, high)
    _value(parent.GetAxis(AXIS["sign"]), SIGNS[sign])
    _value(parent.GetAxis(AXIS["lepton"]), LEPTONS[lepton])
    _range(parent.GetAxis(AXIS["mt"]), selection["mt_min"], None)
    _range(parent.GetAxis(AXIS["njets"]), 0.5, selection["max_jets"] + 0.5)
    other = parent.GetAxis(AXIS["other"])
    if region == "SR":
        _range(other, -0.5, selection["veto_rank"] - 0.5)
    else:
        _range(other, selection["control_rank"] - 0.5, None)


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


def _select(parent, selection, channel, wp, flavour_code, is_data: bool):
    """SV-mass projection of one channel (_channels), PCBT interval and flavour (None: all)."""
    _restrict(parent, selection, *channel)
    _value(parent.GetAxis(AXIS["rank"]), PCBT_RANK[wp])
    if flavour_code is not None:
        _value(parent.GetAxis(AXIS["flavour"]), flavour_code)
    elif not is_data:
        axis = parent.GetAxis(AXIS["flavour"])
        axis.SetRange(_value_bin(axis, 0), _value_bin(axis, len(FLAVOURS) - 1))
    histogram = _projection(parent)
    _reset(parent)
    return histogram


def _names(sign, lepton, region, low, high, wp, flavour):
    directory = f"Wc_{sign}_{lepton}_{region}_passPCBTWP{wp}" + ("" if flavour is None else f"_{flavour}")
    return directory, f"jet_Wc_SV_mass_pt{low:g}to{high:g}_{directory}"


def project_wc(source, destination, edges, selection, is_data: bool) -> int:
    parent = _read(source, is_data)
    written = 0
    for channel in _channels(edges):
        for wp in PCBT_RANK:
            for flavour_code, flavour in _flavours(is_data):
                directory, name = _names(*channel, wp, flavour)
                _write_histogram(destination, "pTSplits", directory, name,
                                 _select(parent, selection, channel, wp, flavour_code, is_data))
                written += 1
    return written


def validate_wc(source, output, edges, selection, is_data: bool) -> dict[str, int]:
    """Every histogram against the parent projected again, the flavour closure, and the sum over PCBT intervals and
    flavours against the parent after the same selection (no restriction in rank or flavour)."""
    parent = _read(source, is_data)
    checks = 0
    for channel in _channels(edges):
        everything = []
        for wp in PCBT_RANK:
            for flavour_code, flavour in _flavours(is_data):
                directory, name = _names(*channel, wp, flavour)
                expected = _select(parent, selection, channel, wp, flavour_code, is_data)
                saved = _output_snapshot(output, directory, name)
                _assert_equal(_snapshot(expected), saved, f"Wc source projection {name}")
                expected.Delete()
                checks += 1
                if flavour is not None or is_data:
                    everything.append(saved)
            if not is_data:
                directory, name = _names(*channel, wp, None)
                _validate_flavours(output, directory, name, FLAVOURS)
                checks += 1
        _restrict(parent, selection, *channel)
        inclusive = _projection(parent)
        _reset(parent)
        _assert_equal(_snapshot(inclusive), _sum_snapshots(everything),
                      f"Wc PCBT x flavour closure to the parent, {channel}")
        inclusive.Delete()
        checks += 1
    return {"closure_checks": checks}


def _histogram(root_file, directory, name):
    histogram = root_file.Get(f"pTSplits/{directory}/{name}")
    if not histogram or not histogram.InheritsFrom("TH1"):
        raise RuntimeError(f"Missing exact fit histogram pTSplits/{directory}/{name}")
    histogram.SetDirectory(0)
    return histogram


def interval_factors(yields, factors, context: str) -> dict[str, float]:
    """Factor of every PCBT interval of one flavour and channel. yields: {wp: template yield}; factors: the values of
    the tagged intervals (TAGGED order). The tagged intervals are multiplied by them and 100-90 by
    (1 - sum_k eff_k K_k) / eff_100-90, which conserves the yield. Nothing to scale when every yield is zero; a
    template with an empty 100-90 interval, or a factor <= 0, is an error."""
    scale = dict(zip(TAGGED, factors))
    if all(yields[wp] == 0.0 for wp in PCBT_RANK):
        return {**scale, "100": 1.0}
    # In yields, so that a sparse cell of negative total (negative generator weights) is not divided by its total.
    remainder = sum(yields[wp] for wp in PCBT_RANK) - sum(yields[wp] * scale[wp] for wp in TAGGED)
    factor = remainder / yields["100"] if yields["100"] != 0.0 else 0.0
    if not factor > 0.0:
        raise RuntimeError(
            f"{context}: 100-90 factor is undefined or <= 0 (yields by interval {yields}, factors {scale})")
    return {**scale, "100": factor}


def write_factor_product(source_path, product_path, edges, factors) -> int:
    """The projections of source_path with the PCBT efficiencies multiplied by factors[flavour][pT bin] (cc uses c, p
    is copied), contents and errors alike. The inclusive histogram is the sum of the scaled flavours."""
    import ROOT

    source = ROOT.TFile.Open(str(source_path), "READ")
    product = ROOT.TFile.Open(str(product_path), "RECREATE")
    if not source or source.IsZombie() or not product or product.IsZombie():
        raise OSError(f"Cannot open {source_path} or create {product_path}")
    written = 0
    try:
        for channel in _channels(edges):
            low, high = channel[-2:]
            inclusive = {wp: None for wp in PCBT_RANK}
            for flavour in FLAVOURS:
                histograms = {wp: _histogram(source, *_names(*channel, wp, flavour)) for wp in PCBT_RANK}
                yields = {wp: sum(h.GetBinContent(cell) for cell in range(h.GetNcells()))
                          for wp, h in histograms.items()}
                key = FACTOR_FLAVOUR[flavour]
                scale = dict.fromkeys(PCBT_RANK, 1.0) if key is None else interval_factors(
                    yields, factors[key][f"{low:g}to{high:g}"], f"{source_path} {channel} flavour {flavour}")
                for wp, histogram in histograms.items():
                    histogram.Scale(scale[wp])
                    if inclusive[wp] is None:
                        inclusive[wp] = histogram.Clone()
                        inclusive[wp].SetDirectory(0)
                    else:
                        inclusive[wp].Add(histogram)
                    directory, name = _names(*channel, wp, flavour)
                    _write_histogram(product, "pTSplits", directory, name, histogram)
                    written += 1
            for wp, histogram in inclusive.items():
                directory, name = _names(*channel, wp, None)
                _write_histogram(product, "pTSplits", directory, name, histogram)
                written += 1
    finally:
        product.Close()
        source.Close()
    return written


def validate_factor_product(source_path, product_path, edges, factors) -> int:
    """Read both files back: every flavour keeps its yield in every channel (1e-9), each tagged template is the factor
    times the source in every cell (contents and SumW2), 100-90 keeps its shape, and the inclusive templates close."""
    import ROOT

    source = ROOT.TFile.Open(str(source_path), "READ")
    product = ROOT.TFile.Open(str(product_path), "READ")
    if not source or source.IsZombie() or not product or product.IsZombie():
        raise OSError(f"Cannot open {source_path} or {product_path}")
    checks = 0
    try:
        for channel in _channels(edges):
            low, high = channel[-2:]
            for flavour in FLAVOURS:
                old = {wp: _output_snapshot(source, *_names(*channel, wp, flavour)) for wp in PCBT_RANK}
                new = {wp: _output_snapshot(product, *_names(*channel, wp, flavour)) for wp in PCBT_RANK}
                context = f"{product_path} {channel} flavour {flavour}"
                before = sum(sum(old[wp][0]) for wp in PCBT_RANK)
                after = sum(sum(new[wp][0]) for wp in PCBT_RANK)
                _assert_equal(((before,), ()), ((after,), ()), f"{context}: yield")
                checks += 1
                factor_100 = sum(new["100"][0]) / sum(old["100"][0]) if sum(old["100"][0]) else 1.0
                key = FACTOR_FLAVOUR[flavour]
                table = (1.0,) * len(TAGGED) if key is None else factors[key][f"{low:g}to{high:g}"]
                for wp, k in (*zip(TAGGED, table), ("100", factor_100)):
                    expected = (tuple(k * v for v in old[wp][0]), tuple(k * k * v for v in old[wp][1]))
                    _assert_equal(expected, new[wp], f"{context}: PCBT {wp} times {k}")
                    checks += 1
            for wp in PCBT_RANK:
                _validate_flavours(product, *_names(*channel, wp, None), FLAVOURS)
                checks += 1
    finally:
        product.Close()
        source.Close()
    return checks
