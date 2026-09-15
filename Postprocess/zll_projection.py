"""Zll compact-parent projections."""

from __future__ import annotations

from projection_core import (
    _projection_nd,
    _range,
    _read_parent,
    _reset,
    _value,
    _value_bin,
    _write_histogram,
)
from selection_catalogue import (
    ZLL_NATIVE_PT_INTERVALS,
    score_category_tokens,
    score_fold_low_token,
)


PCBT_RANK = {"100": 1, "90": 2, "85": 3, "77": 4, "70": 5, "65": 6}

ZLL_FLAVOURS = ("l", "c", "b")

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

# Direct GN2v01 templates deliberately use the existing nominal-rank compact
# diagnostic parent.  It is a separate sufficient parent: its rank selects the
# physical GN2v01 PCBT interval and its c_vs_light axis is only an auxiliary
# composition split.  Never substitute the GN2Flip rank for this coordinate.
DIRECT_ZLL_VARIABLES = (
    "jet1_SV_mass",
    "jet_Zll_probe_pt_interval",
    "jet_Zll_probe_GN2_pcbt_rank",
    "jet_Zll_probe_GN2_c_vs_light",
    "jet_Zll_probe_GN2_probability_status",
)

DIRECT_ZLL_TRUTH_VARIABLES = DIRECT_ZLL_VARIABLES + (
    "jet_Zll_probe_fit_flavour",
)

DIRECT_ZLL_AXIS = {
    "sv": 0,
    "pt": 1,
    "rank": 2,
    "score": 3,
    "status": 4,
    "flavour": 5,
}

# The native direct diagnostics parent stores a categorical native-pT index.
# Common-grid projections require the additive continuous-pT parent below.
# It has the same physical nominal-GN2 rank and auxiliary score, but does not
# depend on the GN2Flip coordinate.  MC adds the fit-flavour axis.
DIRECT_COMMON_ZLL_RECO_PARENT = "ZllCalibrationGN2NominalPtReco"
DIRECT_COMMON_ZLL_TRUTH_PARENT = "ZllCalibrationGN2NominalPtTruth"
DIRECT_COMMON_ZLL_VARIABLES = (
    "jet1_SV_mass",
    "jet1_pt",
    "jet_Zll_probe_GN2_pcbt_rank",
    "jet_Zll_probe_GN2_c_vs_light",
    "jet_Zll_probe_GN2_probability_status",
)
DIRECT_COMMON_ZLL_TRUTH_VARIABLES = DIRECT_COMMON_ZLL_VARIABLES + (
    "jet_Zll_probe_fit_flavour",
)
DIRECT_COMMON_ZLL_AXIS = {
    "sv": 0,
    "pt": 1,
    "rank": 2,
    "score": 3,
    "status": 4,
    "flavour": 5,
}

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


def _direct_zll_reduced_parent(parent, interval_index: int, is_data: bool):
    """Reduce one native pT interval of the nominal-GN2 direct parent.

    The direct compact parent records native Zll pT as a categorical axis,
    rather than the continuous pT axis used by the Flip parent.  The category
    is the physical [low, high) native interval, so no interpolation or
    overlap-based reassignment is permitted here.
    """
    _reset(parent)
    _value(parent.GetAxis(DIRECT_ZLL_AXIS["pt"]), interval_index)
    dimensions = (
        DIRECT_ZLL_AXIS["sv"],
        DIRECT_ZLL_AXIS["rank"],
        DIRECT_ZLL_AXIS["score"],
        DIRECT_ZLL_AXIS["status"],
    )
    axes = {"sv": 0, "rank": 1, "score": 2, "status": 3}
    if not is_data:
        dimensions += (DIRECT_ZLL_AXIS["flavour"],)
        axes["flavour"] = 4
    reduced = _projection_nd(parent, dimensions, "Zll direct GN2v01")
    _reset(parent)
    return reduced, axes


def _direct_zll_common_reduced_parent(parent, low: float, high: float, is_data: bool):
    """Reduce the continuous-pT direct nominal-GN2 parent for one bin."""
    _reset(parent)
    _range(parent.GetAxis(DIRECT_COMMON_ZLL_AXIS["pt"]), low, high)
    dimensions = (
        DIRECT_COMMON_ZLL_AXIS["sv"],
        DIRECT_COMMON_ZLL_AXIS["rank"],
        DIRECT_COMMON_ZLL_AXIS["score"],
        DIRECT_COMMON_ZLL_AXIS["status"],
    )
    axes = {"sv": 0, "rank": 1, "score": 2, "status": 3}
    if not is_data:
        dimensions += (DIRECT_COMMON_ZLL_AXIS["flavour"],)
        axes["flavour"] = 4
    reduced = _projection_nd(parent, dimensions, "Zll direct GN2v01 common-pT")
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
    *,
    physical_tagger: str,
) -> int:
    """Write nominal-GN2 score subdivisions of one explicit PCBT parent."""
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
                        f"Zll_basic_final_{physical_tagger}_"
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
                            physical_tagger="GN2Flip",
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


def _direct_zll(
    source,
    destination,
    schemes,
    is_data: bool,
    score_projections=(),
) -> dict[str, int]:
    """Project direct nominal-GN2v01 Zll templates from their own parent.

    This path is intentionally separate from the GN2Flip projection.  The
    physical region selection is the nominal GN2 rank stored in
    ``Zll_basic_final_GN2Diagnostics*``; GN2Flip is not consulted.
    """
    native = [scheme for scheme in schemes if scheme.name == "native"]
    if len(native) != 1:
        raise RuntimeError(
            "Direct Zll projection requires exactly one pt_schemes.native entry"
        )
    native = native[0]
    native_intervals = tuple(zip(native.edges, native.edges[1:]))
    if native_intervals != tuple(ZLL_NATIVE_PT_INTERVALS):
        raise RuntimeError(
            "Direct Zll projection requires the authoritative native pT intervals "
            f"{tuple(ZLL_NATIVE_PT_INTERVALS)}, got {native_intervals}"
        )

    region = (
        "Zll_basic_final_GN2DiagnosticsReco"
        if is_data
        else "Zll_basic_final_GN2DiagnosticsTruth"
    )
    variables = DIRECT_ZLL_VARIABLES if is_data else DIRECT_ZLL_TRUTH_VARIABLES
    parent = _read_parent(source, region, variables)
    ordinary_written = 0
    score_written = 0
    sparse_projections = 0
    try:
        for interval_index, (low, high) in enumerate(native_intervals, start=1):
            reduced, axes = _direct_zll_reduced_parent(
                parent, interval_index, is_data
            )
            sparse_projections += 1
            try:
                for wp, rank in PCBT_RANK.items():
                    for flavour_code, flavour in _zll_flavours(is_data):
                        _reset(reduced)
                        _value(reduced.GetAxis(axes["rank"]), rank)
                        if not is_data:
                            _set_zll_flavour(
                                reduced.GetAxis(axes["flavour"]), flavour_code
                            )
                        suffix = "" if flavour is None else f"_{flavour}"
                        child = (
                            f"Zll_basic_final_GN2v01_"
                            f"passPCBTWP{wp}{suffix}"
                        )
                        name = f"jet1_SV_mass_pt{low:g}to{high:g}_{child}"
                        _write_histogram(
                            destination,
                            "pTSplits",
                            child,
                            name,
                            reduced.Projection(axes["sv"]),
                        )
                        ordinary_written += 1

                if score_projections:
                    score_written += _write_zll_score_children_from_reduced(
                        destination,
                        reduced,
                        axes,
                        low,
                        high,
                        score_projections,
                        is_data,
                        physical_tagger="GN2v01",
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


def _direct_zll_common(
    source,
    destination,
    schemes,
    is_data: bool,
) -> dict[str, int]:
    """Project direct nominal-GN2 templates on the configured common pT grid.

    The common parent is deliberately separate from the native categorical
    diagnostics parent.  This prevents an invalid algebraic split of native
    mSV histograms (for example 20--50 into 20--40 and 40--50).  Auxiliary
    score children are not emitted here yet; the first combined direct model
    is the unsplit direct baseline and score production remains native-only
    until a separately justified common-grid score model is requested.
    """
    common = [scheme for scheme in schemes if scheme.name == "common"]
    if not common:
        return {"histograms": 0, "score_histograms": 0, "sparse_projections": 0}
    if len(common) != 1:
        raise RuntimeError(
            "Direct common-pT projection requires exactly one pt_schemes.common entry"
        )
    common = common[0]
    region = (
        DIRECT_COMMON_ZLL_RECO_PARENT
        if is_data
        else DIRECT_COMMON_ZLL_TRUTH_PARENT
    )
    variables = (
        DIRECT_COMMON_ZLL_VARIABLES
        if is_data
        else DIRECT_COMMON_ZLL_TRUTH_VARIABLES
    )
    parent = _read_parent(source, region, variables)
    ordinary_written = 0
    sparse_projections = 0
    try:
        for low, high in zip(common.edges, common.edges[1:]):
            reduced, axes = _direct_zll_common_reduced_parent(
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
                                reduced.GetAxis(axes["flavour"]), flavour_code
                            )
                        suffix = "" if flavour is None else f"_{flavour}"
                        child = (
                            f"Zll_basic_final_GN2v01_"
                            f"passPCBTWP{wp}{suffix}"
                        )
                        name = f"jet1_SV_mass_pt{low:g}to{high:g}_{child}"
                        _write_histogram(
                            destination,
                            "pTSplits",
                            child,
                            name,
                            reduced.Projection(axes["sv"]),
                        )
                        ordinary_written += 1
            finally:
                reduced.Delete()
    finally:
        parent.Delete()

    return {
        "histograms": ordinary_written,
        "score_histograms": 0,
        "sparse_projections": sparse_projections,
    }
