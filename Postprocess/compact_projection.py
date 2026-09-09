"""Exact compact-parent projections for fit-ready calibration histograms."""

from __future__ import annotations

import math
from pathlib import Path

from selection_catalogue import (
    W_PROBE_SCORE_AXIS_HIGH,
    score_category_tokens,
    score_fold_low_token,
    wprobe_score_label,
)


PCBT_RANK = {"100": 1, "90": 2, "85": 3, "77": 4, "70": 5, "65": 6}
W_FLAVOURS = ("ll", "lc", "lb", "cl", "cc", "cb", "bl", "bc", "bb")
ZLL_FLAVOURS = ("l", "c", "b")
GN2_PAIRS = (("65", "100"), ("100", "65"), ("65", "90"), ("90", "65"))
GN2_OUTPUT_STATE = {"GN2lt6": "GN2_lt6", "GN2ge6": "GN2_ge6"}
MLB_BINS = ((0.0, 60.0, "0to60"), (60.0, 100.0, "60to100"),
            (100.0, 150.0, "100to150"), (150.0, None, "150toinf"))
RAW_GN2_VARIABLES = (
    "average_SV_mass_Wjets_HyPER", "jet_W1_HyPER_pt", "jet_W2_HyPER_pt",
    "jet_W1_HyPER_PCBT_rank", "jet_W2_HyPER_PCBT_rank",
    "probe_W1_HyPER_GN2", "probe_W2_HyPER_GN2",
)
W_CHARM_VARIABLES = RAW_GN2_VARIABLES + (
    "probe_W1_HyPER_GN2_c_vs_light", "probe_W2_HyPER_GN2_c_vs_light",
    "probe_W1_HyPER_GN2_probability_status",
    "probe_W2_HyPER_GN2_probability_status",
    "probe_W_D1c", "probe_W_exact1c", "probe_W_exact1c_vs_ll",
    "probe_W_D1c_status",
)
W_CHARM_AXIS = {
    "w1_raw": 5, "w2_raw": 6, "w1_score": 7, "w2_score": 8,
    "w1_status": 9, "w2_status": 10, "d1c_max": 11,
    "exact1c": 12, "exact1c_vs_ll": 13, "event_status": 14,
}


ZLL_VARIABLES = (
    "jet1_SV_mass",
    "jet1_pt",
    "jet1_abs_eta",
    "jet_Zll_probe_GN2Flip_pcbt_rank",
    "jet_Zll_probe_GN2_c_vs_light",
    "jet_Zll_probe_GN2_probability_status",
)
ZLL_TRUTH_VARIABLES = ZLL_VARIABLES + (
    "jet_Zll_calibration_fit_flavour",
)
ZLL_AXIS = {
    "sv": 0,
    "pt": 1,
    "eta": 2,
    "rank": 3,
    "score": 4,
    "status": 5,
    "flavour": 6,
}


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


def _matching_edge_bin(axis, value: float, *, upper: bool) -> int:
    """Resolve an exact configured axis edge, allowing only FP representation noise."""
    value = float(value)
    nbins = int(axis.GetNbins())

    probe = (
        math.nextafter(value, -math.inf)
        if upper
        else value
    )
    candidate = int(axis.FindFixBin(probe))

    # ROOT axis edges can differ from the decimal configuration value by a few
    # floating-point ulps.  Inspect only the neighbouring bins so this remains
    # an exact-edge lookup rather than a nearest-bin fallback.
    for bin_number in (candidate - 1, candidate, candidate + 1):
        if not 1 <= bin_number <= nbins:
            continue
        edge = (
            float(axis.GetBinUpEdge(bin_number))
            if upper
            else float(axis.GetBinLowEdge(bin_number))
        )
        if math.isclose(edge, value, rel_tol=0.0, abs_tol=1e-9):
            return bin_number

    kind = "upper" if upper else "lower"
    raise RuntimeError(f"Exact {kind} edge {value:g} is unavailable")


def _range(axis, low: float, high: float | None, *, include_overflow=False):
    first = _matching_edge_bin(axis, low, upper=False)

    if high is None:
        last = int(axis.GetNbins()) + 1
    else:
        last = _matching_edge_bin(axis, high, upper=True)
        if include_overflow:
            last = int(axis.GetNbins()) + 1

    axis.SetRange(first, last)


def _value_bin(axis, value: int | float) -> int:
    """Resolve one categorical value to an in-range parent-axis bin."""
    numeric = float(value)
    selected = int(axis.FindFixBin(numeric))

    if selected < 1 or selected > int(axis.GetNbins()):
        raise RuntimeError(
            f"Categorical value {value} is outside the parent axis"
        )

    low = float(axis.GetBinLowEdge(selected))
    high = float(axis.GetBinUpEdge(selected))
    if not low <= numeric < high:
        raise RuntimeError(
            f"Categorical value {value} is not exactly represented"
        )

    return selected


def _value(axis, value: int | float) -> None:
    selected = _value_bin(axis, value)
    axis.SetRange(selected, selected)


def _score_state(axis, state: str):
    boundary_bin = _matching_edge_bin(axis, 6.0, upper=False)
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



def _ttbar_pt_cells(edges):
    """Yield the maintained triangular W1/W2 pT cells."""
    intervals = tuple(zip(edges, edges[1:]))
    for w1_index, (low1, high1) in enumerate(intervals):
        for w2_index, (low2, high2) in enumerate(intervals):
            if w2_index > w1_index:
                continue
            yield low1, high1, low2, high2


def _ttbar_w_reduced_parent(parent, low1, high1, low2, high2, is_data: bool):
    """Reduce one W pT cell to SV mass, PCBT ranks and optional fit flavour."""
    _reset(parent)
    _range(parent.GetAxis(1), low1, high1)
    _range(parent.GetAxis(2), low2, high2)
    dimensions = (0, 3, 4) + (() if is_data else (5,))
    reduced = _projection_nd(parent, dimensions, "ttbar W core")
    _reset(parent)
    axes = {"sv": 0, "rank1": 1, "rank2": 2}
    if not is_data:
        axes["flavour"] = 3
    return reduced, axes


def _ttbar_w_efficiency_reduced_parent(parent, jet: str):
    """Reduce the source parent once for one W efficiency marginal."""
    if jet == "W1":
        dimensions = (1, 3, 5)
    elif jet == "W2":
        dimensions = (2, 4, 5)
    else:
        raise ValueError(jet)
    _reset(parent)
    reduced = _projection_nd(parent, dimensions, f"ttbar {jet} efficiency")
    _reset(parent)
    return reduced, {"pt": 0, "rank": 1, "pair_flavour": 2}


def _w_auxiliary_dimensions(is_data: bool, raw_pair_tokens, score_splits):
    """Return the minimal rich-W reduced-axis union required by configured outputs."""
    names = ["sv", "rank1", "rank2"]
    source_axes = {
        "sv": 0,
        "rank1": 3,
        "rank2": 4,
        "w1_raw": W_CHARM_AXIS["w1_raw"],
        "w2_raw": W_CHARM_AXIS["w2_raw"],
        "w1_score": W_CHARM_AXIS["w1_score"],
        "w2_score": W_CHARM_AXIS["w2_score"],
        "d1c_max": W_CHARM_AXIS["d1c_max"],
        "exact1c": W_CHARM_AXIS["exact1c"],
        "exact1c_vs_ll": W_CHARM_AXIS["exact1c_vs_ll"],
        "event_status": W_CHARM_AXIS["event_status"],
    }

    if raw_pair_tokens:
        names.extend(("w1_raw", "w2_raw"))

    for score_spec in score_splits:
        if score_spec.mode == "ordered":
            required = ("w1_score", "w2_score", "event_status")
        else:
            if score_spec.score not in {"d1c_max", "exact1c", "exact1c_vs_ll"}:
                raise RuntimeError(
                    f"Unsupported scalar W score {score_spec.score!r} for reduced production"
                )
            required = (score_spec.score, "event_status")
        for name in required:
            if name not in names:
                names.append(name)

    if not is_data:
        names.append("flavour")
        source_axes["flavour"] = len(W_CHARM_VARIABLES)

    dimensions = tuple(source_axes[name] for name in names)
    return dimensions, {name: index for index, name in enumerate(names)}


def _ttbar_w_auxiliary_reduced_parent(parent, low1, high1, low2, high2,
                                        is_data: bool, raw_pair_tokens,
                                        score_splits):
    """Reduce one rich-W pT cell for every configured raw-GN2/score child."""
    _reset(parent)
    _range(parent.GetAxis(1), low1, high1)
    _range(parent.GetAxis(2), low2, high2)
    dimensions, axes = _w_auxiliary_dimensions(
        is_data, raw_pair_tokens, score_splits
    )
    reduced = _projection_nd(parent, dimensions, "ttbar W auxiliary")
    _reset(parent)
    return reduced, axes


def _ttbar_electron_reduced_parent(parent, low, high, is_data: bool):
    """Reduce one bLep pT cell for every configured electron selection."""
    _reset(parent)
    _range(parent.GetAxis(1), low, high)
    dimensions = (0, 2, 3, 4) + (() if is_data else (5,))
    reduced = _projection_nd(parent, dimensions, "ttbar electron")
    _reset(parent)
    axes = {"sv": 0, "rank": 1, "selection": 2, "mlb": 3}
    if not is_data:
        axes["flavour"] = 4
    return reduced, axes



def _ttbar_w_efficiency_inputs(source, destination) -> int:
    """Project exact W1/W2 efficiency marginals from two reduced source views."""
    region = "MuonCalibrationTruthParent"
    variables = (
        "average_SV_mass_Wjets_HyPER", "jet_W1_HyPER_pt", "jet_W2_HyPER_pt",
        "jet_W1_HyPER_PCBT_rank", "jet_W2_HyPER_PCBT_rank",
        "jet_W_HyPER_ordered_fit_flavour",
    )
    parent = _read_parent(source, region, variables)
    written = 0
    try:
        for jet in ("W1", "W2"):
            reduced, axes = _ttbar_w_efficiency_reduced_parent(parent, jet)
            try:
                for wp, rank in PCBT_RANK.items():
                    for flavour_code, flavour in enumerate(ZLL_FLAVOURS):
                        total = None
                        for other_code in range(3):
                            _reset(reduced)
                            _value(reduced.GetAxis(axes["rank"]), rank)
                            pair_code = (
                                3 * flavour_code + other_code
                                if jet == "W1"
                                else 3 * other_code + flavour_code
                            )
                            _value(reduced.GetAxis(axes["pair_flavour"]), pair_code)
                            projected = reduced.Projection(axes["pt"])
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
            finally:
                reduced.Delete()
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
        flavours = ((None, None),) if is_data else (
            (None, None), *tuple(enumerate(W_FLAVOURS))
        )
        for low1, high1, low2, high2 in _ttbar_pt_cells(edges):
            reduced, axes = _ttbar_w_reduced_parent(
                parent, low1, high1, low2, high2, is_data
            )
            try:
                for wp1, rank1 in PCBT_RANK.items():
                    for wp2, rank2 in PCBT_RANK.items():
                        for flavour_code, flavour in flavours:
                            _reset(reduced)
                            _value(reduced.GetAxis(axes["rank1"]), rank1)
                            _value(reduced.GetAxis(axes["rank2"]), rank2)
                            if flavour_code is not None:
                                _value(reduced.GetAxis(axes["flavour"]), flavour_code)
                            suffix = "" if flavour is None else f"_{flavour}"
                            child = (
                                f"Muon_basic_final_HyPER_B_PCBTWP{wp1}_PCBTWP{wp2}{suffix}"
                            )
                            name = (
                                f"jet_bLep_SV_mass_ptW1_{low1:g}to{high1:g}"
                                f"_ptW2_{low2:g}to{high2:g}_{child}"
                            )
                            _write_histogram(
                                destination, "pTSplits", child, name,
                                reduced.Projection(axes["sv"]),
                            )
                            written += 1
            finally:
                reduced.Delete()
    finally:
        parent.Delete()
    return written


def _ttbar_gn2(source, destination, edges, is_data: bool,
                raw_pair_tokens: tuple[str, ...] | None = None) -> int:
    return _ttbar_w_auxiliary(
        source, destination, edges, is_data,
        raw_pair_tokens=raw_pair_tokens,
        score_splits=(),
    )["raw_gn2"]

def _wprobe_score_category_selections(score_spec, category_index: int):
    """Return exact axis selections for one disjoint W-score category.

    Most categories need one selection.  ``exact1c_vs_ll`` has one additional
    representable invalid value (the valid per-W inputs can still give a zero
    ``P_1c + P_ll`` denominator), so its invalid category is the union of two
    disjoint selections.  Keeping that exception here makes the invalid
    population explicit without adding a redundant status axis.
    """
    from selection_catalogue import require_wprobe_score

    score = require_wprobe_score(score_spec.score)
    invalid_index = len(score_spec.edges) + 1
    if score_spec.mode == "ordered":
        if score != "ordered_c_vs_light":
            raise RuntimeError(
                "Only ordered_c_vs_light can use ordered W-score categories"
            )
        states = (("low", "low"), ("low", "high"), ("high", "low"), ("high", "high"))
        if category_index == len(states):
            return (((1, 3), ()),)
        if category_index > len(states):
            raise RuntimeError(f"Invalid ordered W score category index {category_index}")
        w1_state, w2_state = states[category_index]
        selectors = []
        for axis_name, state in (("w1_score", w1_state), ("w2_score", w2_state)):
            selectors.append((
                "range", axis_name,
                0.0 if state == "low" else score_spec.edges[0],
                score_spec.edges[0] if state == "low" else 1.0,
            ))
        return (((0, 0), tuple(selectors)),)

    score_axis_name = {
        "d1c_max": "d1c_max", "exact1c": "exact1c",
        "exact1c_vs_ll": "exact1c_vs_ll",
    }.get(score)
    if score_axis_name is None or score_spec.mode not in {"binary", "multi_bin"}:
        raise RuntimeError(
            f"Score {score!r} is not a scalar event score; use binary or multi_bin "
            "for scalar W-score categories"
        )
    if category_index == invalid_index:
        selections = [((1, 3), ())]
        if score == "exact1c_vs_ll":
            selections.append((
                (0, 0), (("value", score_axis_name, -1.0, None),)
            ))
        return tuple(selections)
    if category_index > invalid_index:
        raise RuntimeError(f"Invalid W score category index {category_index}")
    boundaries = (0.0, *score_spec.edges, 1.0)
    low, high = boundaries[category_index:category_index + 2]
    return (((0, 0), (("range", score_axis_name, low, high),)),)


def _apply_wprobe_score_category_selection(parent, selection, axis_map=W_CHARM_AXIS) -> None:
    status_range, selectors = selection
    event_status = parent.GetAxis(axis_map["event_status"])
    event_status.SetRange(
        _value_bin(event_status, status_range[0]),
        _value_bin(event_status, status_range[1]),
    )
    for selector_type, axis_name, low, high in selectors:
        axis = parent.GetAxis(axis_map[axis_name])
        if selector_type == "value":
            _value(axis, low)
        else:
            # ROOT stores a value exactly equal to the final axis edge in
            # overflow.  The physical W-score domain is closed at 1.0, so the
            # terminal score category must include that overflow cell.
            include_overflow = (
                high is not None
                and math.isclose(
                    float(high),
                    W_PROBE_SCORE_AXIS_HIGH,
                    rel_tol=0.0,
                    abs_tol=1.0e-12,
                )
            )
            _range(
                axis,
                low,
                high,
                include_overflow=include_overflow,
            )


def _projection_nd(parent, dimensions, label: str):
    """Project a small dense view and verify that ROOT kept the requested axes."""
    from array import array

    dimensions = tuple(int(dimension) for dimension in dimensions)
    # ProjectionND returns another THnSparse/THnBase, not a TH1.
    # Request weighted-error propagation explicitly with "E".
    reduced = parent.ProjectionND(len(dimensions), array("i", dimensions), "E")
    if not reduced or int(reduced.GetNdimensions()) != len(dimensions):
        raise RuntimeError(
            f"{label} reduction returned {0 if not reduced else reduced.GetNdimensions()} "
            f"dimensions, expected {len(dimensions)}"
        )
    for output_axis, parent_axis in enumerate(dimensions):
        _verify_dense_axis(
            reduced.GetAxis(output_axis), parent.GetAxis(parent_axis),
            f"{label} axis {output_axis} (parent {parent_axis})",
        )

    # THnBase exposes GetSumw2(), not TH1::GetSumw2N().
    # A negative value means weighted-error storage is disabled; zero is valid
    # for an empty projected selection.
    if float(reduced.GetSumw2()) < 0.0:
        raise RuntimeError(f"{label} reduction lost Sumw2 storage")

    return reduced



def _wprobe_score_reduced_parent(parent, score_spec, is_data: bool):
    """Retain only SV mass, score axes, validity and (for MC) flavour."""
    if score_spec.mode == "ordered":
        dimensions = (0, W_CHARM_AXIS["w1_score"], W_CHARM_AXIS["w2_score"],
                      W_CHARM_AXIS["event_status"])
        axis_map = {"w1_score": 1, "w2_score": 2, "event_status": 3}
    else:
        score_axis = W_CHARM_AXIS[score_spec.score]
        dimensions = (0, score_axis, W_CHARM_AXIS["event_status"])
        axis_map = {score_spec.score: 1, "event_status": 2}
    if not is_data:
        dimensions += (len(W_CHARM_VARIABLES),)
        axis_map["flavour"] = len(dimensions) - 1
    return _projection_nd(parent, dimensions, "W-probe score"), axis_map

def _ttbar_w_auxiliary(source, destination, edges, is_data: bool,
                        raw_pair_tokens: tuple[str, ...] | None = None,
                        score_splits=()) -> dict[str, int]:
    """Publish all configured raw-GN2 and W-score children from one rich-parent pass."""
    from selection_catalogue import (
        require_raw_gn2_parent_pair,
        require_wprobe_score_edge,
    )

    if raw_pair_tokens is None:
        raw_pair_tokens = tuple("x".join(pair) for pair in GN2_PAIRS)
    raw_pairs = tuple(
        tuple(require_raw_gn2_parent_pair(token).split("x", 1))
        for token in raw_pair_tokens
    )
    for score_spec in score_splits:
        for edge in score_spec.edges:
            require_wprobe_score_edge(edge)

    if not raw_pairs and not score_splits:
        return {"raw_gn2": 0, "score": 0, "source_reductions": 0}

    region = "MuonCalibrationRawGN2Parent" if is_data else "MuonCalibrationRawGN2TruthParent"
    variables = W_CHARM_VARIABLES + (() if is_data else ("jet_W_HyPER_ordered_fit_flavour",))
    parent = _read_parent(source, region, variables)
    raw_written = 0
    score_written = 0
    source_reductions = 0
    flavours = ((None, None),) if is_data else (
        (None, None), *tuple(enumerate(W_FLAVOURS))
    )

    try:
        for low1, high1, low2, high2 in _ttbar_pt_cells(edges):
            reduced, axes = _ttbar_w_auxiliary_reduced_parent(
                parent, low1, high1, low2, high2, is_data,
                raw_pair_tokens, score_splits,
            )
            source_reductions += 1
            try:
                for wp1, wp2 in raw_pairs:
                    score_axis_name = "w1_raw" if wp1 == "65" else "w2_raw"
                    for flavour_code, flavour in flavours:
                        for state in ("GN2lt6", "GN2ge6"):
                            _reset(reduced)
                            _value(reduced.GetAxis(axes["rank1"]), PCBT_RANK[wp1])
                            _value(reduced.GetAxis(axes["rank2"]), PCBT_RANK[wp2])
                            if flavour_code is not None:
                                _value(reduced.GetAxis(axes["flavour"]), flavour_code)
                            _score_state(reduced.GetAxis(axes[score_axis_name]), state)
                            suffix = "" if flavour is None else f"_{flavour}"
                            child = (
                                f"Muon_basic_final_HyPER_B_PCBTWP{wp1}_PCBTWP{wp2}{suffix}"
                            )
                            output_state = GN2_OUTPUT_STATE[state]
                            name = (
                                f"average_SV_mass_Wjets_HyPER_ptW1_{low1:g}to{high1:g}"
                                f"_ptW2_{low2:g}to{high2:g}_{output_state}_{child}"
                            )
                            _write_histogram(
                                destination, "pTSplits", child, name,
                                reduced.Projection(axes["sv"]),
                            )
                            raw_written += 1

                for score_spec in score_splits:
                    label = wprobe_score_label(score_spec.score)
                    categories = score_category_tokens(
                        label, score_spec.mode, score_spec.edges
                    )
                    for pair_token in score_spec.parents:
                        wp1, wp2 = pair_token.split("x", 1)
                        for flavour_code, flavour in flavours:
                            for category_index, category in enumerate(categories):
                                projected_total = None
                                for selection in _wprobe_score_category_selections(
                                    score_spec, category_index
                                ):
                                    _reset(reduced)
                                    _value(
                                        reduced.GetAxis(axes["rank1"]),
                                        PCBT_RANK[wp1],
                                    )
                                    _value(
                                        reduced.GetAxis(axes["rank2"]),
                                        PCBT_RANK[wp2],
                                    )
                                    if not is_data:
                                        flavour_axis = axes["flavour"]
                                        if flavour_code is None:
                                            reduced.GetAxis(flavour_axis).SetRange(
                                                _value_bin(reduced.GetAxis(flavour_axis), 0),
                                                _value_bin(reduced.GetAxis(flavour_axis), 8),
                                            )
                                        else:
                                            _value(
                                                reduced.GetAxis(flavour_axis),
                                                flavour_code,
                                            )
                                    _apply_wprobe_score_category_selection(
                                        reduced, selection, axes
                                    )
                                    projected = reduced.Projection(axes["sv"])
                                    projected.SetDirectory(0)
                                    if projected_total is None:
                                        projected_total = projected
                                    else:
                                        projected_total.Add(projected)
                                        projected.Delete()
                                suffix = "" if flavour is None else f"_{flavour}"
                                child = (
                                    f"Muon_basic_final_HyPER_B_PCBTWP{wp1}_PCBTWP{wp2}{suffix}"
                                )
                                name = (
                                    f"average_SV_mass_Wjets_HyPER_ptW1_{low1:g}to{high1:g}"
                                    f"_ptW2_{low2:g}to{high2:g}_{category}_{child}"
                                )
                                _write_histogram(
                                    destination, "pTSplits", child, name,
                                    projected_total,
                                )
                                score_written += 1
            finally:
                reduced.Delete()
    finally:
        parent.Delete()

    return {
        "raw_gn2": raw_written,
        "score": score_written,
        "source_reductions": source_reductions,
    }



def _ttbar_w_score(source, destination, edges, is_data: bool,
                   score_splits=()) -> int:
    return _ttbar_w_auxiliary(
        source, destination, edges, is_data,
        raw_pair_tokens=(),
        score_splits=score_splits,
    )["score"]

_WMAX_PARENT_RANK = {"WP90": 0, "WP85": 1, "WP77": 2}


def _set_electron_selection_range(parent, selection, axis_index: int = 3) -> None:
    axis = parent.GetAxis(axis_index)
    if selection.token == "base":
        low, high = 0, 3
    elif selection.wp_rank in _WMAX_PARENT_RANK:
        low, high = 0, _WMAX_PARENT_RANK[selection.wp_rank]
    else:
        raise RuntimeError(
            f"Selection {selection.token!r} is incompatible with the ttbar "
            "ElectronCalibration parent: required W-jet axes are absent"
        )
    axis.SetRange(_value_bin(axis, low), _value_bin(axis, high))



def _ttbar_electron(source, destination, edges, is_data: bool,
                    selection_tokens: tuple[str, ...] | None = None) -> int:
    from selection_catalogue import require_selection

    region = "ElectronCalibrationParent" if is_data else "ElectronCalibrationTruthParent"
    variables = (
        "jet_bLep_HyPER_SV_mass", "jet_bLep_HyPER_pt",
        "jet_bLep_HyPER_GN2_quantile", "max_W_HyPER_GN2_WP_rank",
        "probe_HyPER_m_lb",
    ) + (() if is_data else ("jet_bLep_HyPER_fit_flavour",))
    parent = _read_parent(source, region, variables)
    if selection_tokens is None:
        selection_tokens = ("WAnti90",)
    selections = tuple(
        require_selection(token, fit_approved=True) for token in selection_tokens
    )
    written = 0
    flavours = ((None, None),) if is_data else (
        (None, None), *tuple(enumerate(ZLL_FLAVOURS))
    )
    try:
        for low, high in zip(edges, edges[1:]):
            reduced, axes = _ttbar_electron_reduced_parent(
                parent, low, high, is_data
            )
            try:
                for selection in selections:
                    output_region = (
                        "Electron_basic_final_HyPER_B"
                        if selection.token == "base"
                        else f"Electron_basic_final_HyPER_B_{selection.token}"
                    )
                    for wp, rank in PCBT_RANK.items():
                        for flavour_code, flavour in flavours:
                            suffix = "" if flavour is None else f"_{flavour}"
                            child = f"{output_region}_passPCBTWP{wp}{suffix}"
                            if wp == "100":
                                for mlb_low, mlb_high, label in MLB_BINS:
                                    _reset(reduced)
                                    _set_electron_selection_range(
                                        reduced, selection, axes["selection"]
                                    )
                                    _value(reduced.GetAxis(axes["rank"]), rank)
                                    if flavour_code is not None:
                                        _value(
                                            reduced.GetAxis(axes["flavour"]),
                                            flavour_code,
                                        )
                                    _range(
                                        reduced.GetAxis(axes["mlb"]),
                                        mlb_low, mlb_high,
                                    )
                                    mlb_name = (
                                        f"jet_bLep_SV_mass_pt{low:g}to{high:g}"
                                        f"_mLB_{label}_{child}"
                                    )
                                    _write_histogram(
                                        destination, "pTSplits", child, mlb_name,
                                        reduced.Projection(axes["sv"]),
                                    )
                                    written += 1
                            else:
                                _reset(reduced)
                                _set_electron_selection_range(
                                    reduced, selection, axes["selection"]
                                )
                                _value(reduced.GetAxis(axes["rank"]), rank)
                                if flavour_code is not None:
                                    _value(
                                        reduced.GetAxis(axes["flavour"]),
                                        flavour_code,
                                    )
                                name = (
                                    f"jet_bLep_SV_mass_pt{low:g}to{high:g}_{child}"
                                )
                                _write_histogram(
                                    destination, "pTSplits", child, name,
                                    reduced.Projection(axes["sv"]),
                                )
                                written += 1
            finally:
                reduced.Delete()
    finally:
        parent.Delete()
    return written

def _axis_edges(axis) -> tuple[float, ...]:
    return tuple(
        float(axis.GetBinLowEdge(index))
        for index in range(1, axis.GetNbins() + 1)
    ) + (float(axis.GetBinUpEdge(axis.GetNbins())),)


def _verify_dense_axis(dense_axis, parent_axis, label: str) -> None:
    if int(dense_axis.GetNbins()) != int(parent_axis.GetNbins()):
        raise RuntimeError(
            f"Zll reduced {label} axis has {dense_axis.GetNbins()} bins, "
            f"expected {parent_axis.GetNbins()}"
        )
    if _axis_edges(dense_axis) != _axis_edges(parent_axis):
        raise RuntimeError(f"Zll reduced {label} axis edges differ from the parent")


def _zll_reduced_parent(parent, low: float, high: float, is_data: bool):
    'Reduce one pT interval while retaining the full Fit-relevant Zll state.'
    _reset(parent)
    _range(parent.GetAxis(ZLL_AXIS["pt"]), low, high)
    dimensions = (
        ZLL_AXIS["sv"],
        ZLL_AXIS["rank"],
        ZLL_AXIS["score"],
        ZLL_AXIS["status"],
    )
    axes = {"sv": 0, "rank": 1, "score": 2, "status": 3}
    if not is_data:
        dimensions += (ZLL_AXIS["flavour"],)
        axes["flavour"] = 4
    reduced = _projection_nd(parent, dimensions, "Zll")
    _reset(parent)
    return reduced, axes


def _set_zll_flavour(axis, flavour_code: int | None) -> None:
    'Select one physical fit flavour, or all valid fit flavours.'
    if flavour_code is None:
        axis.SetRange(_value_bin(axis, 0), _value_bin(axis, 2))
    else:
        _value(axis, flavour_code)


def _zll_flavours(is_data: bool):
    return ((None, None),) if is_data else (
        (None, None),
        *tuple(enumerate(ZLL_FLAVOURS)),
    )


def _zll_score_variant_category_range(
    parent,
    category_index: int,
    variant,
    *,
    score_axis_index: int,
    status_axis_index: int,
) -> None:
    'Select one disjoint Zll score category, including explicit invalid.'
    status_axis = parent.GetAxis(status_axis_index)
    invalid_index = len(variant.edges) + 1
    if category_index == invalid_index:
        status_axis.SetRange(
            _value_bin(status_axis, 1),
            _value_bin(status_axis, 5),
        )
        return
    if category_index > invalid_index:
        raise RuntimeError(f"Invalid Zll score category index {category_index}")

    _value(status_axis, 0)
    boundaries = (0.0, *variant.edges, 1.0)
    low, high = boundaries[category_index:category_index + 2]
    _range(
        parent.GetAxis(score_axis_index),
        low,
        high,
        include_overflow=(category_index == len(variant.edges)),
    )


def _project_zll_score_category(
    reduced,
    axes,
    interval_rank: int,
    flavour_code: int | None,
    category_index: int,
    variant,
    is_data: bool,
):
    _reset(reduced)
    _value(reduced.GetAxis(axes["rank"]), interval_rank)
    if not is_data:
        _set_zll_flavour(reduced.GetAxis(axes["flavour"]), flavour_code)
    _zll_score_variant_category_range(
        reduced,
        category_index,
        variant,
        score_axis_index=axes["score"],
        status_axis_index=axes["status"],
    )
    projected = reduced.Projection(axes["sv"])
    projected.SetDirectory(0)
    return projected


def _write_zll_score_children_from_reduced(
    destination,
    reduced,
    axes,
    low: float,
    high: float,
    score_projections,
    is_data: bool,
) -> int:
    'Write GN2v01 score subdivisions of the already-selected GN2Flip parent.'
    from selection_catalogue import (
        require_zll_pcbt_interval,
        require_zll_score_edge,
    )

    written = 0
    for projection in score_projections:
        if projection.score != "c_vs_light":
            raise RuntimeError(
                f"Unsupported Zll production score {projection.score!r}"
            )
        for variant in projection.resolved_variants():
            for edge in variant.edges:
                require_zll_score_edge(edge)

            categories = score_category_tokens("C", variant.mode, variant.edges)
            for parent_label in (variant.parents or projection.parents):
                interval = require_zll_pcbt_interval(parent_label)
                for flavour_code, flavour in _zll_flavours(is_data):
                    suffix = "" if flavour is None else f"_{flavour}"
                    child = (
                        f"Zll_basic_final_GN2Flip_"
                        f"passPCBTWP{interval.pass_wp}{suffix}"
                    )

                    for category_index, category_token in enumerate(categories):
                        projected = _project_zll_score_category(
                            reduced,
                            axes,
                            interval.rank,
                            flavour_code,
                            category_index,
                            variant,
                            is_data,
                        )
                        name = (
                            f"jet1_SV_mass_pt{low:g}to{high:g}_"
                            f"{category_token}_{child}"
                        )
                        _write_histogram(
                            destination,
                            "pTSplits",
                            child,
                            name,
                            projected,
                        )
                        written += 1

                    if variant.mode == "binary":
                        low_hist = _project_zll_score_category(
                            reduced,
                            axes,
                            interval.rank,
                            flavour_code,
                            0,
                            variant,
                            is_data,
                        )
                        invalid_hist = _project_zll_score_category(
                            reduced,
                            axes,
                            interval.rank,
                            flavour_code,
                            len(variant.edges) + 1,
                            variant,
                            is_data,
                        )
                        low_hist.Add(invalid_hist)
                        invalid_hist.Delete()
                        rest_token = score_fold_low_token("C", variant.edges)
                        rest_name = (
                            f"jet1_SV_mass_pt{low:g}to{high:g}_"
                            f"{rest_token}_{child}"
                        )
                        _write_histogram(
                            destination,
                            "pTSplits",
                            child,
                            rest_name,
                            low_hist,
                        )
                        written += 1

    return written


def _zll(
    source,
    destination,
    schemes,
    is_data: bool,
    score_projections=(),
) -> dict[str, int]:
    'Project ordinary and auxiliary-score Zll templates from one parent.'
    region = (
        "ZllCalibrationGN2FlipParent"
        if is_data
        else "ZllCalibrationGN2FlipTruthParent"
    )
    variables = ZLL_VARIABLES if is_data else ZLL_TRUTH_VARIABLES
    parent = _read_parent(source, region, variables)

    score_scheme_name = None
    if score_projections:
        native = [scheme for scheme in schemes if scheme.name == "native"]
        if len(native) != 1:
            raise RuntimeError(
                "Zll score production requires exactly one pt_schemes.native "
                f"entry, got {[scheme.name for scheme in schemes]}"
            )
        score_scheme_name = native[0].name

    ordinary_written = 0
    score_written = 0
    sparse_projections = 0
    try:
        for scheme in schemes:
            for low, high in zip(scheme.edges, scheme.edges[1:]):
                reduced, axes = _zll_reduced_parent(
                    parent, low, high, is_data
                )
                sparse_projections += 1
                try:
                    for wp, rank in PCBT_RANK.items():
                        for flavour_code, flavour in _zll_flavours(is_data):
                            _reset(reduced)
                            _value(reduced.GetAxis(axes["rank"]), rank)
                            if not is_data:
                                _set_zll_flavour(
                                    reduced.GetAxis(axes["flavour"]),
                                    flavour_code,
                                )
                            suffix = "" if flavour is None else f"_{flavour}"
                            child = (
                                f"Zll_basic_final_GN2Flip_"
                                f"passPCBTWP{wp}{suffix}"
                            )
                            name = (
                                f"jet1_SV_mass_pt{low:g}to{high:g}_{child}"
                            )
                            _write_histogram(
                                destination,
                                "pTSplits",
                                child,
                                name,
                                reduced.Projection(axes["sv"]),
                            )
                            ordinary_written += 1

                    if score_projections and scheme.name == score_scheme_name:
                        score_written += _write_zll_score_children_from_reduced(
                            destination,
                            reduced,
                            axes,
                            low,
                            high,
                            score_projections,
                            is_data,
                        )
                finally:
                    reduced.Delete()
    finally:
        parent.Delete()

    return {
        "histograms": ordinary_written,
        "score_histograms": score_written,
        "sparse_projections": sparse_projections,
    }


def project_compact_parents(source_path: Path, output_path: Path, topology: str,
                            schemes, is_data: bool,
                            selections: tuple[str, ...] | None = None,
                            raw_gn2_pairs: tuple[str, ...] | None = None,
                            score_projections=(),
                            wprobe_score_splits=()) -> dict:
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
            auxiliary = _ttbar_w_auxiliary(
                source, destination, schemes[0].edges, is_data,
                raw_pair_tokens=raw_gn2_pairs,
                score_splits=wprobe_score_splits,
            )
            result = {
                "w_core": _ttbar_w(source, destination, schemes[0].edges, is_data),
                "w_raw_gn2": auxiliary["raw_gn2"],
                "w_score": auxiliary["score"],
                "electron": _ttbar_electron(
                    source, destination, schemes[0].edges, is_data, selections,
                ),
            }
            if not is_data:
                result["w_efficiency_inputs"] = _ttbar_w_efficiency_inputs(
                    source, destination
                )
        elif topology == "zll":
            zll_result = _zll(
                source,
                destination,
                schemes,
                is_data,
                score_projections=score_projections,
            )
            result = {
                "zll": {
                    "histograms": zll_result["histograms"],
                    "sparse_projections": zll_result["sparse_projections"],
                },
                "zll_score": zll_result["score_histograms"],
            }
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


def _validate_wprobe_score_children(source, output, edges, is_data: bool,
                                    score_splits=()) -> int:
    """Check each configured W score partition against independent source projections."""
    if not score_splits:
        return 0
    parent_region = (
        "MuonCalibrationRawGN2Parent" if is_data
        else "MuonCalibrationRawGN2TruthParent"
    )
    variables = W_CHARM_VARIABLES + (() if is_data else ("jet_W_HyPER_ordered_fit_flavour",))
    parent = _read_parent(source, parent_region, variables)
    expected_paths = set()
    category_markers = set()
    checks = 0
    try:
        for score_spec in score_splits:
            label = wprobe_score_label(score_spec.score)
            categories = score_category_tokens(label, score_spec.mode, score_spec.edges)
            category_markers.update(f"_{category}_" for category in categories)
            for pair_token in score_spec.parents:
                wp1, wp2 = pair_token.split("x", 1)
                for category_index, category in enumerate(categories):
                    for flavour_code, flavour in (
                        ((None, None),) if is_data else
                        ((None, None), *tuple(enumerate(W_FLAVOURS)))
                    ):
                        for w1_index, (low1, high1) in enumerate(zip(edges, edges[1:])):
                            for w2_index, (low2, high2) in enumerate(zip(edges, edges[1:])):
                                # Match the ordinary W output's triangular pT convention.
                                if w2_index > w1_index:
                                    continue
                                expected = []
                                for selection in _wprobe_score_category_selections(
                                    score_spec, category_index
                                ):
                                    _reset(parent)
                                    _range(parent.GetAxis(1), low1, high1)
                                    _range(parent.GetAxis(2), low2, high2)
                                    _value(parent.GetAxis(3), PCBT_RANK[wp1])
                                    _value(parent.GetAxis(4), PCBT_RANK[wp2])
                                    if flavour_code is not None:
                                        _value(parent.GetAxis(len(W_CHARM_VARIABLES)), flavour_code)
                                    _apply_wprobe_score_category_selection(parent, selection)
                                    expected.append(_projected_snapshot(parent))
                                expected = _sum_snapshots(expected)
                                suffix = "" if flavour is None else f"_{flavour}"
                                child = (
                                    f"Muon_basic_final_HyPER_B_PCBTWP{wp1}_PCBTWP{wp2}{suffix}"
                                )
                                name = (
                                    f"average_SV_mass_Wjets_HyPER_ptW1_{low1:g}to{high1:g}"
                                    f"_ptW2_{low2:g}to{high2:g}_{category}_{child}"
                                )
                                actual = _output_snapshot(output, child, name)
                                _assert_equal(
                                    expected, actual,
                                    f"W score source projection {pair_token} "
                                    f"pT {low1:g}-{high1:g}/{low2:g}-{high2:g} {category}",
                                )
                                expected_paths.add(f"pTSplits/{child}/{name}")
                                if not is_data and flavour is None:
                                    _validate_flavours(output, child, name, W_FLAVOURS)
                                checks += 1

                # The configured score categories are exhaustive and disjoint;
                # check their Sumw/Sumw2 closure against the ordinary parent.
                for w1_index, (low1, high1) in enumerate(zip(edges, edges[1:])):
                    for w2_index, (low2, high2) in enumerate(zip(edges, edges[1:])):
                        if w2_index > w1_index:
                            continue
                        for flavour_code, flavour in (
                            ((None, None),) if is_data else
                            ((None, None), *tuple(enumerate(W_FLAVOURS)))
                        ):
                            suffix = "" if flavour is None else f"_{flavour}"
                            child = (
                                f"Muon_basic_final_HyPER_B_PCBTWP{wp1}_PCBTWP{wp2}{suffix}"
                            )
                            parts = []
                            for category in categories:
                                name = (
                                    f"average_SV_mass_Wjets_HyPER_ptW1_{low1:g}to{high1:g}"
                                    f"_ptW2_{low2:g}to{high2:g}_{category}_{child}"
                                )
                                parts.append(_output_snapshot(output, child, name))
                            ordinary = (
                                f"jet_bLep_SV_mass_ptW1_{low1:g}to{high1:g}"
                                f"_ptW2_{low2:g}to{high2:g}_{child}"
                            )
                            _assert_equal(
                                _output_snapshot(output, child, ordinary),
                                _sum_snapshots(parts),
                                f"W score partition closure {pair_token} "
                                f"pT {low1:g}-{high1:g}/{low2:g}-{high2:g}{suffix}",
                            )
    finally:
        parent.Delete()

    split = output.GetDirectory("pTSplits")
    actual_paths = set()
    for region_key in split.GetListOfKeys() or []:
        region_name = str(region_key.GetName())
        directory = split.GetDirectory(region_name)
        if not directory:
            continue
        for key in directory.GetListOfKeys() or []:
            name = str(key.GetName())
            if any(marker in f"_{name}_" for marker in category_markers):
                actual_paths.add(f"pTSplits/{region_name}/{name}")
    if actual_paths != expected_paths:
        raise RuntimeError(
            "W-probe score child inventory mismatch: "
            f"missing={sorted(expected_paths - actual_paths)}, "
            f"extra={sorted(actual_paths - expected_paths)}"
        )
    return checks


def _validate_ttbar(source, output, edges, is_data: bool,
                    selection_tokens: tuple[str, ...] | None = None,
                    raw_pair_tokens: tuple[str, ...] | None = None,
                    wprobe_score_splits=()) -> dict[str, int]:
    from selection_catalogue import require_raw_gn2_parent_pair, require_selection

    if selection_tokens is None:
        selection_tokens = ("WAnti90",)
    if len(selection_tokens) != len(set(selection_tokens)):
        raise RuntimeError(f"Duplicate ttbar derived selections: {selection_tokens}")
    selections = tuple(
        require_selection(token, fit_approved=True) for token in selection_tokens
    )
    if raw_pair_tokens is None:
        raw_pair_tokens = tuple(f"{wp1}x{wp2}" for wp1, wp2 in GN2_PAIRS)
    if len(raw_pair_tokens) != len(set(raw_pair_tokens)):
        raise RuntimeError(f"Duplicate raw-GN2 parent pairs: {raw_pair_tokens}")
    raw_pairs = tuple(
        require_raw_gn2_parent_pair(token) for token in raw_pair_tokens
    )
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
    raw_variables = W_CHARM_VARIABLES + (() if is_data else ("jet_W_HyPER_ordered_fit_flavour",))
    raw = _read_parent(source, raw_region, raw_variables)
    try:
        for pair in raw_pairs:
            wp1, wp2 = pair.split("x")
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
                    ordinary_name = (
                        f"jet_bLep_SV_mass_ptW1_{low1:g}to{high1:g}"
                        f"_ptW2_{low2:g}to{high2:g}_{region}"
                    )
                    _assert_equal(
                        _output_snapshot(output, region, ordinary_name),
                        _sum_snapshots(pieces),
                        "raw GN2 children to ordinary W-template closure",
                    )
                    if not is_data:
                        for state in ("GN2lt6", "GN2ge6"):
                            name = (
                                f"average_SV_mass_Wjets_HyPER_ptW1_{low1:g}to{high1:g}"
                                f"_ptW2_{low2:g}to{high2:g}_{GN2_OUTPUT_STATE[state]}_{region}"
                            )
                            _validate_flavours(output, region, name, W_FLAVOURS)
                    checks += 1
                    _reset(raw)
    finally:
        raw.Delete()

    score_checks = _validate_wprobe_score_children(
        source, output, edges, is_data, wprobe_score_splits,
    )

    electron_region = "ElectronCalibrationParent" if is_data else "ElectronCalibrationTruthParent"
    electron_variables = (
        "jet_bLep_HyPER_SV_mass", "jet_bLep_HyPER_pt",
        "jet_bLep_HyPER_GN2_quantile", "max_W_HyPER_GN2_WP_rank",
        "probe_HyPER_m_lb",
    ) + (() if is_data else ("jet_bLep_HyPER_fit_flavour",))
    electron = _read_parent(source, electron_region, electron_variables)
    try:
        output_file = output
        split = output_file.GetDirectory("pTSplits")
        if not split:
            raise RuntimeError("Missing pTSplits while validating ttbar electron selections")
        expected_regions = set()
        for selection in selections:
            output_region = (
                "Electron_basic_final_HyPER_B"
                if selection.token == "base"
                else f"Electron_basic_final_HyPER_B_{selection.token}"
            )
            flavour_suffixes = ("",) if is_data else ("", "_l", "_c", "_b")
            expected_regions.update(
                f"{output_region}_passPCBTWP{wp}{suffix}"
                for wp in PCBT_RANK
                for suffix in flavour_suffixes
            )
        actual_regions = {
            str(key.GetName())
            for key in split.GetListOfKeys() or []
            if str(key.GetName()).startswith("Electron_basic_final_HyPER_B")
        }
        if actual_regions != expected_regions:
            raise RuntimeError(
                "ttbar electron selection inventory mismatch: "
                f"missing={sorted(expected_regions - actual_regions)}, "
                f"extra={sorted(actual_regions - expected_regions)}"
            )
        for low, high in zip(edges, edges[1:]):
            for selection in selections:
                _range(electron.GetAxis(1), low, high)
                electron.GetAxis(2).SetRange(
                    electron.GetAxis(2).FindFixBin(1), electron.GetAxis(2).FindFixBin(6)
                )
                _set_electron_selection_range(electron, selection)
                expected = _projected_snapshot(electron)
                rank_parts = []
                output_region = (
                    "Electron_basic_final_HyPER_B"
                    if selection.token == "base"
                    else f"Electron_basic_final_HyPER_B_{selection.token}"
                )
                for wp in PCBT_RANK:
                    region = f"{output_region}_passPCBTWP{wp}"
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
    return {"closure_checks": checks + score_checks}


def _validate_zll(source, output, schemes, is_data: bool) -> dict[str, int]:
    region = "ZllCalibrationGN2FlipParent" if is_data else "ZllCalibrationGN2FlipTruthParent"
    variables = ZLL_VARIABLES if is_data else ZLL_TRUTH_VARIABLES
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


def _validate_zll_score_children(
    source,
    output,
    schemes,
    score_projections,
    is_data: bool,
) -> int:
    'Validate score children against the canonical GN2Flip parent.'
    from selection_catalogue import require_zll_pcbt_interval

    if not score_projections:
        return 0

    native = [scheme for scheme in schemes if scheme.name == "native"]
    if len(native) != 1:
        raise RuntimeError(
            "Zll score validation requires exactly one pt_schemes.native entry"
        )
    native = native[0]

    region = (
        "ZllCalibrationGN2FlipParent"
        if is_data
        else "ZllCalibrationGN2FlipTruthParent"
    )
    variables = ZLL_VARIABLES if is_data else ZLL_TRUTH_VARIABLES
    parent = _read_parent(source, region, variables)

    expected_paths = set()
    checks = 0
    try:
        for projection in score_projections:
            if projection.score != "c_vs_light":
                raise RuntimeError(
                    f"Unsupported Zll validation score {projection.score!r}"
                )

            for variant in projection.resolved_variants():
                categories = score_category_tokens(
                    "C", variant.mode, variant.edges
                )
                for parent_label in (variant.parents or projection.parents):
                    interval = require_zll_pcbt_interval(parent_label)

                    for low, high in zip(native.edges, native.edges[1:]):
                        for flavour_code, flavour in _zll_flavours(is_data):
                            expected_parts = []
                            output_parts = []
                            suffix = "" if flavour is None else f"_{flavour}"
                            child = (
                                f"Zll_basic_final_GN2Flip_"
                                f"passPCBTWP{interval.pass_wp}{suffix}"
                            )

                            for category_index, category in enumerate(categories):
                                _reset(parent)
                                _range(
                                    parent.GetAxis(ZLL_AXIS["pt"]),
                                    low,
                                    high,
                                )
                                _value(
                                    parent.GetAxis(ZLL_AXIS["rank"]),
                                    interval.rank,
                                )
                                if not is_data:
                                    _set_zll_flavour(
                                        parent.GetAxis(ZLL_AXIS["flavour"]),
                                        flavour_code,
                                    )
                                _zll_score_variant_category_range(
                                    parent,
                                    category_index,
                                    variant,
                                    score_axis_index=ZLL_AXIS["score"],
                                    status_axis_index=ZLL_AXIS["status"],
                                )
                                expected_category = _projected_snapshot(parent)
                                expected_parts.append(expected_category)

                                name = (
                                    f"jet1_SV_mass_pt{low:g}to{high:g}_"
                                    f"{category}_{child}"
                                )
                                output_category = _output_snapshot(
                                    output, child, name
                                )
                                output_parts.append(output_category)
                                _assert_equal(
                                    expected_category,
                                    output_category,
                                    f"Zll GN2Flip score source projection "
                                    f"{parent_label} pT {low:g}-{high:g} "
                                    f"{category}{suffix}",
                                )
                                expected_paths.add(
                                    f"pTSplits/{child}/{name}"
                                )

                                if flavour is None and not is_data:
                                    _validate_flavours(
                                        output,
                                        child,
                                        name,
                                        ZLL_FLAVOURS,
                                    )

                            expected_sum = _sum_snapshots(expected_parts)
                            output_sum = _sum_snapshots(output_parts)
                            _assert_equal(
                                expected_sum,
                                output_sum,
                                f"Zll score output closure {parent_label} "
                                f"pT {low:g}-{high:g}{suffix}",
                            )

                            ordinary_name = (
                                f"jet1_SV_mass_pt{low:g}to{high:g}_{child}"
                            )
                            ordinary = _output_snapshot(
                                output, child, ordinary_name
                            )
                            _assert_equal(
                                ordinary,
                                output_sum,
                                f"Zll GN2Flip parent = score partition "
                                f"{parent_label} pT {low:g}-{high:g}{suffix}",
                            )

                            if variant.mode == "binary":
                                rest_token = score_fold_low_token(
                                    "C", variant.edges
                                )
                                rest_name = (
                                    f"jet1_SV_mass_pt{low:g}to{high:g}_"
                                    f"{rest_token}_{child}"
                                )
                                rest = _output_snapshot(
                                    output, child, rest_name
                                )
                                expected_rest = _sum_snapshots(
                                    (expected_parts[0], expected_parts[-1])
                                )
                                _assert_equal(
                                    expected_rest,
                                    rest,
                                    f"Zll fold-low rest closure {parent_label} "
                                    f"pT {low:g}-{high:g}{suffix}",
                                )
                                expected_paths.add(
                                    f"pTSplits/{child}/{rest_name}"
                                )
                                if flavour is None and not is_data:
                                    _validate_flavours(
                                        output,
                                        child,
                                        rest_name,
                                        ZLL_FLAVOURS,
                                    )

                            checks += 1
    finally:
        parent.Delete()

    split = output.GetDirectory("pTSplits")
    actual_paths = set()
    for region_key in split.GetListOfKeys() or []:
        region_name = str(region_key.GetName())
        if not region_name.startswith("Zll_basic_final_GN2Flip_"):
            continue
        directory = split.GetDirectory(region_name)
        for key in directory.GetListOfKeys() or []:
            name = str(key.GetName())
            if "_C_" in f"_{name}_":
                actual_paths.add(f"pTSplits/{region_name}/{name}")

    if actual_paths != expected_paths:
        raise RuntimeError(
            "Zll score child inventory mismatch: "
            f"missing={sorted(expected_paths - actual_paths)}, "
            f"extra={sorted(actual_paths - expected_paths)}"
        )

    return checks


def validate_compact_output(source_path: Path, output_path: Path, topology: str,
                            schemes, is_data: bool,
                            selections: tuple[str, ...] | None = None,
                            raw_gn2_pairs: tuple[str, ...] | None = None,
                            score_projections=(),
                            wprobe_score_splits=()) -> dict[str, int]:
    import ROOT

    source = ROOT.TFile.Open(str(source_path), "READ")
    output = ROOT.TFile.Open(str(output_path), "READ")
    if not source or source.IsZombie() or not output or output.IsZombie():
        raise RuntimeError(f"Cannot open compact projection validation files: {source_path}, {output_path}")
    try:
        if topology == "ttbar":
            return _validate_ttbar(
                source, output, schemes[0].edges, is_data, selections,
                raw_gn2_pairs,
                wprobe_score_splits,
            )
        if topology == "zll":
            result = _validate_zll(source, output, schemes, is_data)
            result["closure_checks"] += _validate_zll_score_children(
                source,
                output,
                schemes,
                score_projections,
                is_data,
            )
            return result
        raise ValueError(topology)
    finally:
        output.Close()
        source.Close()
