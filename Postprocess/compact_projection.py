"""Exact compact-parent projections for fit-ready calibration histograms."""

from __future__ import annotations

import math
from pathlib import Path


PCBT_RANK = {"100": 1, "90": 2, "85": 3, "77": 4, "70": 5, "65": 6}
W_FLAVOURS = ("ll", "lc", "lb", "cl", "cc", "cb", "bl", "bc", "bb")
ZLL_FLAVOURS = ("l", "c", "b")
GN2_PAIRS = (("65", "100"), ("100", "65"), ("65", "90"), ("90", "65"))
GN2_OUTPUT_STATE = {"GN2lt6": "GN2_lt6", "GN2ge6": "GN2_ge6"}
MLB_BINS = ((0.0, 60.0, "0to60"), (60.0, 100.0, "60to100"),
            (100.0, 150.0, "100to150"), (150.0, None, "150toinf"))


def _histogram_name(region: str, variables: tuple[str, ...]) -> str:
    return "hist_nd_" + "_vs_".join(variables) + "_" + region


def _read_parent(root_file, region: str, variables: tuple[str, ...]):
    directory = root_file.GetDirectory(f"NOSYS/{region}")
    path = f"NOSYS/{region}/{_histogram_name(region, variables)}"
    key = directory.GetKey(_histogram_name(region, variables)) if directory else None
    if not key:
        raise RuntimeError(f"Missing exact compact parent {path}")
    parent = key.ReadObj()
    if not parent or not parent.InheritsFrom("THnBase"):
        raise RuntimeError(f"Compact parent is not THnBase: {path}")
    if int(parent.GetNdimensions()) != len(variables):
        raise RuntimeError(
            f"Wrong compact-parent dimension for {path}: "
            f"{parent.GetNdimensions()} != {len(variables)}"
        )
    return parent


def _range(axis, low: float, high: float | None, *, include_overflow=False):
    first = int(axis.FindFixBin(low))
    if first < 1 or float(axis.GetBinLowEdge(first)) != low:
        raise RuntimeError(f"Exact lower edge {low:g} is unavailable")
    if high is None:
        last = int(axis.GetNbins()) + 1
    else:
        last = int(axis.FindFixBin(math.nextafter(high, -math.inf)))
        if last > axis.GetNbins() or float(axis.GetBinUpEdge(last)) != high:
            raise RuntimeError(f"Exact upper edge {high:g} is unavailable")
        if include_overflow:
            last = int(axis.GetNbins()) + 1
    axis.SetRange(first, last)


def _value(axis, value: int):
    selected = int(axis.FindFixBin(float(value)))
    if selected < 1 or selected > axis.GetNbins():
        raise RuntimeError(f"Categorical value {value} is outside the parent axis")
    if not (axis.GetBinLowEdge(selected) <= value < axis.GetBinUpEdge(selected)):
        raise RuntimeError(f"Categorical value {value} is not exactly represented")
    axis.SetRange(selected, selected)


def _score_state(axis, state: str):
    boundary = 6.0
    boundary_bin = int(axis.FindFixBin(boundary))
    if boundary_bin < 1 or float(axis.GetBinLowEdge(boundary_bin)) != boundary:
        raise RuntimeError("Exact raw-GN2 threshold 6 is unavailable")
    if state == "GN2lt6":
        axis.SetRange(0, boundary_bin - 1)
    elif state == "GN2ge6":
        axis.SetRange(boundary_bin, axis.GetNbins() + 1)
    else:
        raise ValueError(state)


def _reset(parent):
    for index in range(parent.GetNdimensions()):
        parent.GetAxis(index).SetRange(0, 0)


def _write_histogram(destination, root_path: str, region: str, name: str, histogram) -> None:
    try:
        histogram.SetDirectory(0)
        histogram.SetName(name)
        histogram.SetTitle(name)
        if histogram.GetSumw2N() <= 0:
            histogram.Sumw2()
        for cell in range(histogram.GetNcells()):
            if not math.isfinite(histogram.GetBinContent(cell)) or not math.isfinite(
                histogram.GetBinError(cell)
            ):
                raise RuntimeError(f"Non-finite projected cell: {region}/{name}/{cell}")
        root = destination.GetDirectory(root_path)
        if not root:
            root = destination
            for component in root_path.split("/"):
                root = root.GetDirectory(component) or root.mkdir(component)
        directory = root.GetDirectory(region) or root.mkdir(region)
        if directory.GetKey(name):
            raise RuntimeError(
                f"Duplicate projected histogram {root_path}/{region}/{name}"
            )
        directory.cd()
        if histogram.Write(name) <= 0:
            raise RuntimeError(
                f"Failed to write {root_path}/{region}/{name}"
            )
    finally:
        histogram.Delete()


def _write(destination, region: str, name: str, parent) -> None:
    _write_histogram(
        destination,
        "pTSplits",
        region,
        name,
        parent.Projection(0),
    )


def _ttbar_w_efficiency_inputs(source, destination) -> int:
    """Project the exact W1/W2 marginals used by Fit efficiency truth."""
    region = "MuonCalibrationTruthParent"
    variables = (
        "average_SV_mass_Wjets_HyPER", "jet_W1_HyPER_pt", "jet_W2_HyPER_pt",
        "jet_W1_HyPER_PCBT_rank", "jet_W2_HyPER_PCBT_rank",
        "jet_W_HyPER_ordered_fit_flavour",
    )
    parent = _read_parent(source, region, variables)
    written = 0
    try:
        for jet, pt_axis, rank_axis in (("W1", 1, 3), ("W2", 2, 4)):
            for wp, rank in PCBT_RANK.items():
                for flavour_code, flavour in enumerate(ZLL_FLAVOURS):
                    total = None
                    for other_code in range(3):
                        _reset(parent)
                        _value(parent.GetAxis(rank_axis), rank)
                        pair_code = (
                            3 * flavour_code + other_code
                            if jet == "W1"
                            else 3 * other_code + flavour_code
                        )
                        _value(parent.GetAxis(5), pair_code)
                        projected = parent.Projection(pt_axis)
                        projected.SetDirectory(0)
                        if total is None:
                            total = projected
                        else:
                            total.Add(projected)
                            projected.Delete()
                    output_region = f"WProbe_{jet}_passPCBTWP{wp}_{flavour}"
                    name = f"jet_{jet}_HyPER_pt_{output_region}"
                    _write_histogram(
                        destination,
                        "pTSplits/efficiencyInputs",
                        output_region,
                        name,
                        total,
                    )
                    written += 1
        _reset(parent)
    finally:
        parent.Delete()
    return written


def _ttbar_w(source, destination, edges, is_data: bool) -> int:
    region = "MuonCalibrationParent" if is_data else "MuonCalibrationTruthParent"
    variables = (
        "average_SV_mass_Wjets_HyPER", "jet_W1_HyPER_pt", "jet_W2_HyPER_pt",
        "jet_W1_HyPER_PCBT_rank", "jet_W2_HyPER_PCBT_rank",
    ) + (() if is_data else ("jet_W_HyPER_ordered_fit_flavour",))
    parent = _read_parent(source, region, variables)
    written = 0
    try:
        for wp1, rank1 in PCBT_RANK.items():
            for wp2, rank2 in PCBT_RANK.items():
                if (wp1, wp2) in GN2_PAIRS:
                    continue
                flavours = ((None, None),) if is_data else (
                    (None, None), *tuple(enumerate(W_FLAVOURS))
                )
                for flavour_code, flavour in flavours:
                    _value(parent.GetAxis(3), rank1)
                    _value(parent.GetAxis(4), rank2)
                    if flavour_code is not None:
                        _value(parent.GetAxis(5), flavour_code)
                    suffix = "" if flavour is None else f"_{flavour}"
                    child = f"Muon_basic_final_HyPER_B_PCBTWP{wp1}_PCBTWP{wp2}{suffix}"
                    for w1_index, (low1, high1) in enumerate(zip(edges, edges[1:])):
                        _range(parent.GetAxis(1), low1, high1)
                        for w2_index, (low2, high2) in enumerate(zip(edges, edges[1:])):
                            if w2_index > w1_index:
                                continue
                            _range(parent.GetAxis(2), low2, high2)
                            name = (
                                f"jet_bLep_SV_mass_ptW1_{low1:g}to{high1:g}"
                                f"_ptW2_{low2:g}to{high2:g}_{child}"
                            )
                            _write(destination, child, name, parent)
                            written += 1
                    _reset(parent)
    finally:
        parent.Delete()
    return written


def _ttbar_gn2(source, destination, edges, is_data: bool) -> int:
    region = "MuonCalibrationRawGN2Parent" if is_data else "MuonCalibrationRawGN2TruthParent"
    variables = (
        "average_SV_mass_Wjets_HyPER", "jet_W1_HyPER_pt", "jet_W2_HyPER_pt",
        "jet_W1_HyPER_PCBT_rank", "jet_W2_HyPER_PCBT_rank",
        "probe_W1_HyPER_GN2", "probe_W2_HyPER_GN2",
    ) + (() if is_data else ("jet_W_HyPER_ordered_fit_flavour",))
    parent = _read_parent(source, region, variables)
    written = 0
    try:
        for wp1, wp2 in GN2_PAIRS:
            score_axis = 5 if wp1 == "65" else 6
            flavours = ((None, None),) if is_data else (
                (None, None), *tuple(enumerate(W_FLAVOURS))
            )
            for flavour_code, flavour in flavours:
                for state in ("GN2lt6", "GN2ge6"):
                    _value(parent.GetAxis(3), PCBT_RANK[wp1])
                    _value(parent.GetAxis(4), PCBT_RANK[wp2])
                    if flavour_code is not None:
                        _value(parent.GetAxis(7), flavour_code)
                    _score_state(parent.GetAxis(score_axis), state)
                    suffix = "" if flavour is None else f"_{flavour}"
                    child = f"Muon_basic_final_HyPER_B_PCBTWP{wp1}_PCBTWP{wp2}{suffix}"
                    output_state = GN2_OUTPUT_STATE[state]
                    for w1_index, (low1, high1) in enumerate(zip(edges, edges[1:])):
                        _range(parent.GetAxis(1), low1, high1)
                        for w2_index, (low2, high2) in enumerate(zip(edges, edges[1:])):
                            if w2_index > w1_index:
                                continue
                            _range(parent.GetAxis(2), low2, high2)
                            name = (
                                f"average_SV_mass_Wjets_HyPER_ptW1_{low1:g}to{high1:g}"
                                f"_ptW2_{low2:g}to{high2:g}_{output_state}_{child}"
                            )
                            _write(destination, child, name, parent)
                            written += 1
                    _reset(parent)
    finally:
        parent.Delete()
    return written


def _ttbar_electron(source, destination, edges, is_data: bool) -> int:
    region = "ElectronCalibrationParent" if is_data else "ElectronCalibrationTruthParent"
    variables = (
        "jet_bLep_HyPER_SV_mass", "jet_bLep_HyPER_pt",
        "jet_bLep_HyPER_GN2_quantile", "max_W_HyPER_GN2_WP_rank",
        "probe_HyPER_m_lb",
    ) + (() if is_data else ("jet_bLep_HyPER_fit_flavour",))
    parent = _read_parent(source, region, variables)
    written = 0
    try:
        for wp, rank in PCBT_RANK.items():
            flavours = ((None, None),) if is_data else (
                (None, None), *tuple(enumerate(ZLL_FLAVOURS))
            )
            for flavour_code, flavour in flavours:
                _reset(parent)
                _value(parent.GetAxis(3), 0)  # maintained WAnti90 selection
                _value(parent.GetAxis(2), rank)
                if flavour_code is not None:
                    _value(parent.GetAxis(5), flavour_code)
                suffix = "" if flavour is None else f"_{flavour}"
                child = f"Electron_basic_final_HyPER_B_WAnti90_passPCBTWP{wp}{suffix}"
                for low, high in zip(edges, edges[1:]):
                    _range(parent.GetAxis(1), low, high)
                    if wp == "100":
                        for mlb_low, mlb_high, label in MLB_BINS:
                            _range(parent.GetAxis(4), mlb_low, mlb_high)
                            mlb_name = (
                                f"jet_bLep_SV_mass_pt{low:g}to{high:g}_mLB_{label}_{child}"
                            )
                            _write(destination, child, mlb_name, parent)
                            written += 1
                    else:
                        name = f"jet_bLep_SV_mass_pt{low:g}to{high:g}_{child}"
                        _write(destination, child, name, parent)
                        written += 1
                    _reset(parent)
                    _value(parent.GetAxis(3), 0)
                    _value(parent.GetAxis(2), rank)
                    if flavour_code is not None:
                        _value(parent.GetAxis(5), flavour_code)
    finally:
        parent.Delete()
    return written


def _zll(source, destination, schemes, is_data: bool) -> int:
    region = "ZllCalibrationGN2FlipParent" if is_data else "ZllCalibrationGN2FlipTruthParent"
    variables = (
        "jet1_SV_mass", "jet1_pt", "jet1_abs_eta",
        "jet_Zll_probe_GN2Flip_pcbt_rank",
    ) + (() if is_data else ("jet_Zll_calibration_fit_flavour",))
    parent = _read_parent(source, region, variables)
    written = 0
    try:
        for scheme in schemes:
            for wp, rank in PCBT_RANK.items():
                flavours = ((None, None),) if is_data else (
                    (None, None), *tuple(enumerate(ZLL_FLAVOURS))
                )
                for flavour_code, flavour in flavours:
                    _value(parent.GetAxis(3), rank)
                    if flavour_code is not None:
                        _value(parent.GetAxis(4), flavour_code)
                    suffix = "" if flavour is None else f"_{flavour}"
                    child = f"Zll_basic_final_GN2Flip_passPCBTWP{wp}{suffix}"
                    for low, high in zip(scheme.edges, scheme.edges[1:]):
                        _range(parent.GetAxis(1), low, high)
                        name = f"jet1_SV_mass_pt{low:g}to{high:g}_{child}"
                        _write(destination, child, name, parent)
                        written += 1
                    _reset(parent)
    finally:
        parent.Delete()
    return written


def project_compact_parents(source_path: Path, output_path: Path, topology: str,
                            schemes, is_data: bool) -> dict[str, int]:
    """Project one explicit data or MC compact-parent contract."""
    import ROOT

    source = ROOT.TFile.Open(str(source_path), "READ")
    if not source or source.IsZombie():
        raise RuntimeError(f"Cannot open compact-parent source {source_path}")
    destination = ROOT.TFile.Open(str(output_path), "RECREATE")
    if not destination or destination.IsZombie():
        source.Close()
        raise RuntimeError(f"Cannot create compact projection output {output_path}")
    try:
        if topology == "ttbar":
            if len(schemes) != 1:
                raise RuntimeError("ttbar compact projection requires one pT scheme")
            result = {
                "w_core": _ttbar_w(source, destination, schemes[0].edges, is_data),
                "w_raw_gn2": _ttbar_gn2(source, destination, schemes[0].edges, is_data),
                "electron": _ttbar_electron(source, destination, schemes[0].edges, is_data),
            }
            if not is_data:
                result["w_efficiency_inputs"] = _ttbar_w_efficiency_inputs(
                    source, destination
                )
        elif topology == "zll":
            result = {"zll": _zll(source, destination, schemes, is_data)}
        else:
            raise ValueError(f"Unknown topology {topology!r}")
        destination.Write()
        return result
    finally:
        destination.Close()
        source.Close()


def _snapshot(histogram) -> tuple[tuple[float, ...], tuple[float, ...]]:
    return (
        tuple(float(histogram.GetBinContent(cell)) for cell in range(histogram.GetNcells())),
        tuple(float(histogram.GetBinError(cell)) ** 2 for cell in range(histogram.GetNcells())),
    )


def _sum_snapshots(items):
    if not items:
        raise RuntimeError("Cannot validate an empty histogram partition")
    contents = [0.0] * len(items[0][0])
    errors2 = [0.0] * len(items[0][1])
    for item_contents, item_errors2 in items:
        if len(item_contents) != len(contents):
            raise RuntimeError("Histogram partition has incompatible binning")
        for index, value in enumerate(item_contents):
            contents[index] += value
        for index, value in enumerate(item_errors2):
            errors2[index] += value
    return tuple(contents), tuple(errors2)


def _assert_equal(left, right, context: str, tolerance: float = 1.0e-9):
    for label, lhs, rhs in (("Sumw", left[0], right[0]), ("Sumw2", left[1], right[1])):
        if len(lhs) != len(rhs):
            raise RuntimeError(f"{context}: {label} bin-count mismatch")
        for index, (a, b) in enumerate(zip(lhs, rhs)):
            scale = max(1.0, abs(a), abs(b))
            if abs(a - b) > tolerance * scale:
                raise RuntimeError(
                    f"{context}: {label} mismatch in cell {index}: {a} != {b}"
                )


def _output_snapshot(output, region: str, name: str):
    path = f"pTSplits/{region}/{name}"
    histogram = output.Get(path)
    if not histogram or not histogram.InheritsFrom("TH1") or histogram.GetDimension() != 1:
        raise RuntimeError(f"Missing exact one-dimensional fit histogram {path}")
    if histogram.GetSumw2N() <= 0:
        raise RuntimeError(f"Missing Sumw2 storage in {path}")
    result = _snapshot(histogram)
    histogram.Delete()
    return result


def _projected_snapshot(parent):
    histogram = parent.Projection(0)
    try:
        return _snapshot(histogram)
    finally:
        histogram.Delete()


def _validate_flavours(output, inclusive_region: str, inclusive_name: str,
                       flavours: tuple[str, ...]) -> None:
    inclusive = _output_snapshot(output, inclusive_region, inclusive_name)
    parts = []
    for flavour in flavours:
        region = f"{inclusive_region}_{flavour}"
        parts.append(_output_snapshot(output, region, f"{inclusive_name}_{flavour}"))
    _assert_equal(inclusive, _sum_snapshots(parts), f"flavour closure for {inclusive_name}")


def _validate_ttbar(source, output, edges, is_data: bool) -> dict[str, int]:
    core_region = "MuonCalibrationParent" if is_data else "MuonCalibrationTruthParent"
    core_variables = (
        "average_SV_mass_Wjets_HyPER", "jet_W1_HyPER_pt", "jet_W2_HyPER_pt",
        "jet_W1_HyPER_PCBT_rank", "jet_W2_HyPER_PCBT_rank",
    ) + (() if is_data else ("jet_W_HyPER_ordered_fit_flavour",))
    core = _read_parent(source, core_region, core_variables)
    checks = 0
    try:
        for w1_index, (low1, high1) in enumerate(zip(edges, edges[1:])):
            for w2_index, (low2, high2) in enumerate(zip(edges, edges[1:])):
                if w2_index > w1_index:
                    continue
                _range(core.GetAxis(1), low1, high1)
                _range(core.GetAxis(2), low2, high2)
                core.GetAxis(3).SetRange(
                    core.GetAxis(3).FindFixBin(1), core.GetAxis(3).FindFixBin(6)
                )
                core.GetAxis(4).SetRange(
                    core.GetAxis(4).FindFixBin(1), core.GetAxis(4).FindFixBin(6)
                )
                expected = _projected_snapshot(core)
                parts = []
                for wp1 in PCBT_RANK:
                    for wp2 in PCBT_RANK:
                        region = f"Muon_basic_final_HyPER_B_PCBTWP{wp1}_PCBTWP{wp2}"
                        stem = (
                            f"jet_bLep_SV_mass_ptW1_{low1:g}to{high1:g}"
                            f"_ptW2_{low2:g}to{high2:g}"
                        )
                        if (wp1, wp2) in GN2_PAIRS:
                            state_parts = []
                            for state in ("GN2lt6", "GN2ge6"):
                                name = (
                                    f"average_SV_mass_Wjets_HyPER_"
                                    f"ptW1_{low1:g}to{high1:g}_ptW2_{low2:g}to{high2:g}_"
                                    f"{GN2_OUTPUT_STATE[state]}_{region}"
                                )
                                state_parts.append(_output_snapshot(output, region, name))
                                if not is_data:
                                    _validate_flavours(output, region, name, W_FLAVOURS)
                            parts.append(_sum_snapshots(state_parts))
                        else:
                            name = f"{stem}_{region}"
                            parts.append(_output_snapshot(output, region, name))
                            if not is_data:
                                _validate_flavours(output, region, name, W_FLAVOURS)
                _assert_equal(expected, _sum_snapshots(parts), "W PCBT partition closure")
                checks += 1
                _reset(core)
    finally:
        core.Delete()

    raw_region = "MuonCalibrationRawGN2Parent" if is_data else "MuonCalibrationRawGN2TruthParent"
    raw_variables = (
        "average_SV_mass_Wjets_HyPER", "jet_W1_HyPER_pt", "jet_W2_HyPER_pt",
        "jet_W1_HyPER_PCBT_rank", "jet_W2_HyPER_PCBT_rank",
        "probe_W1_HyPER_GN2", "probe_W2_HyPER_GN2",
    ) + (() if is_data else ("jet_W_HyPER_ordered_fit_flavour",))
    raw = _read_parent(source, raw_region, raw_variables)
    try:
        for wp1, wp2 in GN2_PAIRS:
            for w1_index, (low1, high1) in enumerate(zip(edges, edges[1:])):
                for w2_index, (low2, high2) in enumerate(zip(edges, edges[1:])):
                    if w2_index > w1_index:
                        continue
                    _range(raw.GetAxis(1), low1, high1)
                    _range(raw.GetAxis(2), low2, high2)
                    _value(raw.GetAxis(3), PCBT_RANK[wp1])
                    _value(raw.GetAxis(4), PCBT_RANK[wp2])
                    expected = _projected_snapshot(raw)
                    region = f"Muon_basic_final_HyPER_B_PCBTWP{wp1}_PCBTWP{wp2}"
                    pieces = []
                    for state in ("GN2lt6", "GN2ge6"):
                        name = (
                            f"average_SV_mass_Wjets_HyPER_ptW1_{low1:g}to{high1:g}"
                            f"_ptW2_{low2:g}to{high2:g}_{GN2_OUTPUT_STATE[state]}_{region}"
                        )
                        pieces.append(_output_snapshot(output, region, name))
                    _assert_equal(expected, _sum_snapshots(pieces), "raw GN2 threshold closure")
                    checks += 1
                    _reset(raw)
    finally:
        raw.Delete()

    electron_region = "ElectronCalibrationParent" if is_data else "ElectronCalibrationTruthParent"
    electron_variables = (
        "jet_bLep_HyPER_SV_mass", "jet_bLep_HyPER_pt",
        "jet_bLep_HyPER_GN2_quantile", "max_W_HyPER_GN2_WP_rank",
        "probe_HyPER_m_lb",
    ) + (() if is_data else ("jet_bLep_HyPER_fit_flavour",))
    electron = _read_parent(source, electron_region, electron_variables)
    try:
        for low, high in zip(edges, edges[1:]):
            _range(electron.GetAxis(1), low, high)
            electron.GetAxis(2).SetRange(
                electron.GetAxis(2).FindFixBin(1), electron.GetAxis(2).FindFixBin(6)
            )
            _value(electron.GetAxis(3), 0)
            expected = _projected_snapshot(electron)
            rank_parts = []
            for wp in PCBT_RANK:
                region = f"Electron_basic_final_HyPER_B_WAnti90_passPCBTWP{wp}"
                if wp == "100":
                    mlb_parts = []
                    for _, _, label in MLB_BINS:
                        name = (
                            f"jet_bLep_SV_mass_pt{low:g}to{high:g}_mLB_{label}_{region}"
                        )
                        mlb_parts.append(_output_snapshot(output, region, name))
                        if not is_data:
                            _validate_flavours(output, region, name, ZLL_FLAVOURS)
                    rank_parts.append(_sum_snapshots(mlb_parts))
                else:
                    name = f"jet_bLep_SV_mass_pt{low:g}to{high:g}_{region}"
                    rank_parts.append(_output_snapshot(output, region, name))
                    if not is_data:
                        _validate_flavours(output, region, name, ZLL_FLAVOURS)
            _assert_equal(expected, _sum_snapshots(rank_parts), "electron PCBT/mLB closure")
            checks += 1
            _reset(electron)
    finally:
        electron.Delete()
    return {"closure_checks": checks}


def _validate_zll(source, output, schemes, is_data: bool) -> dict[str, int]:
    region = "ZllCalibrationGN2FlipParent" if is_data else "ZllCalibrationGN2FlipTruthParent"
    variables = (
        "jet1_SV_mass", "jet1_pt", "jet1_abs_eta", "jet_Zll_probe_GN2Flip_pcbt_rank",
    ) + (() if is_data else ("jet_Zll_calibration_fit_flavour",))
    parent = _read_parent(source, region, variables)
    checks = 0
    try:
        for scheme in schemes:
            for low, high in zip(scheme.edges, scheme.edges[1:]):
                _range(parent.GetAxis(1), low, high)
                parent.GetAxis(3).SetRange(
                    parent.GetAxis(3).FindFixBin(1), parent.GetAxis(3).FindFixBin(6)
                )
                expected = _projected_snapshot(parent)
                parts = []
                for wp in PCBT_RANK:
                    child = f"Zll_basic_final_GN2Flip_passPCBTWP{wp}"
                    name = f"jet1_SV_mass_pt{low:g}to{high:g}_{child}"
                    parts.append(_output_snapshot(output, child, name))
                    if not is_data:
                        _validate_flavours(output, child, name, ZLL_FLAVOURS)
                _assert_equal(expected, _sum_snapshots(parts), "Zll PCBT partition closure")
                checks += 1
                _reset(parent)
    finally:
        parent.Delete()
    return {"closure_checks": checks}


def validate_compact_output(source_path: Path, output_path: Path, topology: str,
                            schemes, is_data: bool) -> dict[str, int]:
    import ROOT

    source = ROOT.TFile.Open(str(source_path), "READ")
    output = ROOT.TFile.Open(str(output_path), "READ")
    if not source or source.IsZombie() or not output or output.IsZombie():
        raise RuntimeError(f"Cannot open compact projection validation files: {source_path}, {output_path}")
    try:
        if topology == "ttbar":
            return _validate_ttbar(source, output, schemes[0].edges, is_data)
        if topology == "zll":
            return _validate_zll(source, output, schemes, is_data)
        raise ValueError(topology)
    finally:
        output.Close()
        source.Close()
