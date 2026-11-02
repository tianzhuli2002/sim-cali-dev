"""Zll compact-parent projections."""

from __future__ import annotations

from projection_core import (
    _projection_nd,
    _range,
    _read_parent,
    _reset,
    _value,
    _value_bin,
    _assert_exact_zero,
    _write_histogram,
)
from selection_catalogue import (
    ZLL_PCBT_INTERVALS,
    ZLL_NATIVE_PT_INTERVALS,
    ZLL_PHYSICAL_TAGGERS as CANONICAL_ZLL_PHYSICAL_TAGGERS,
    ZLL_PHYSICAL_RANK_AXES,
    require_zll_physical_tagger,
    zll_pcbt_interval_labels,
    score_category_tokens,
    score_fold_low_token,
)


PCBT_RANK = {str(item.pass_wp): item.rank for item in ZLL_PCBT_INTERVALS}

ZLL_FLAVOURS = ("l", "c", "b")

# One continuous-pT parent is the maintained source for both physical
# response coordinates.  The rank selected below is the only difference
# between the GN2Flip and direct nominal-GN2 projections.
SHARED_ZLL_RECO_PARENT = "ZllCalibrationTaggerReco"
SHARED_ZLL_TRUTH_PARENT = "ZllCalibrationTaggerTruth"
SHARED_ZLL_VARIABLES = (
    "jet1_SV_mass",
    "jet1_pt",
    "jet_Zll_probe_GN2Flip_pcbt_rank",
    "jet_Zll_probe_GN2_pcbt_rank",
    "jet_Zll_probe_GN2_c_vs_light",
    "jet_Zll_probe_GN2_probability_status",
)
SHARED_ZLL_TRUTH_VARIABLES = SHARED_ZLL_VARIABLES + (
    "jet_Zll_probe_fit_flavour",
)
SHARED_ZLL_AXIS = {
    "sv": 0,
    "pt": 1,
    "flip_rank": 2,
    "nominal_rank": 3,
    "score": 4,
    "status": 5,
    "flavour": 6,
}

# Dedicated raw-GN2 parent.  Keep this separate from the c-vs-light parent:
# the fit never needs the full raw_b x c_vs_light Cartesian product.
RAW_ZLL_RECO_PARENT = "ZllCalibrationTaggerRawReco"
RAW_ZLL_TRUTH_PARENT = "ZllCalibrationTaggerRawTruth"

RAW_ZLL_VARIABLES = (
    "jet1_SV_mass",
    "jet1_pt",
    "jet_Zll_probe_GN2Flip_pcbt_rank",
    "jet_Zll_probe_GN2_pcbt_rank",
    "jet_Zll_probe_GN2_b_discriminant",
    "jet_Zll_probe_GN2_probability_status",
)

RAW_ZLL_TRUTH_VARIABLES = RAW_ZLL_VARIABLES + (
    "jet_Zll_probe_fit_flavour",
)

RAW_ZLL_AXIS = {
    "sv": 0,
    "pt": 1,
    "flip_rank": 2,
    "nominal_rank": 3,
    "raw_b": 4,
    "status": 5,
    "flavour": 6,
}

ZLL_PHYSICAL_TAGGERS = {
    tagger: {
        "rank_axis": "flip_rank" if tagger == "GN2Flip" else "nominal_rank",
        "rank_variable": ZLL_PHYSICAL_RANK_AXES[tagger],
        "output_token": tagger,
    }
    for tagger in CANONICAL_ZLL_PHYSICAL_TAGGERS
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

# Sufficient MC parent for the nominal-GN2 65-0 HIER3 partition.  Keeping raw
# GN2 and CvsLight together is required to form the disjoint joint categories.
JOINT_ZLL_TRUTH_PARENT = "ZllCalibrationGN2NominalPtJointTruth"
JOINT_ZLL_TRUTH_VARIABLES = (
    "jet1_SV_mass",
    "jet1_pt",
    "jet_Zll_probe_GN2_pcbt_rank",
    "jet_Zll_probe_GN2_b_discriminant",
    "jet_Zll_probe_GN2_c_vs_light",
    "jet_Zll_probe_GN2_probability_status",
    "jet_Zll_probe_fit_flavour",
)
JOINT_ZLL_RECO_PARENT = "ZllCalibrationGN2NominalPtJointReco"
JOINT_ZLL_RECO_VARIABLES = JOINT_ZLL_TRUTH_VARIABLES[:-1]
JOINT_ZLL_RECO_AXIS = {
    "sv": 0,
    "pt": 1,
    "rank": 2,
    "raw_b": 3,
    "score": 4,
    "status": 5,
}
JOINT_ZLL_AXIS = {
    "sv": 0,
    "pt": 1,
    "rank": 2,
    "raw_b": 3,
    "score": 4,
    "status": 5,
    "flavour": 6,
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


def _shared_zll_reduced_parent(
    parent,
    low: float,
    high: float,
    is_data: bool,
    physical_tagger: str,
):
    """Reduce the shared continuous-pT Zll source for one pT interval.

    The shared parent deliberately retains both physical rank coordinates.  A
    projection chooses exactly one of them according to ``physical_tagger``;
    the other rank remains available for diagnostics but can never affect the
    fit-region selection accidentally.
    """
    try:
        mapping = ZLL_PHYSICAL_TAGGERS[require_zll_physical_tagger(physical_tagger)]
    except (KeyError, ValueError) as exc:
        raise ValueError(
            f"Unsupported Zll physical tagger {physical_tagger!r}; "
            f"expected {tuple(ZLL_PHYSICAL_TAGGERS)}"
        ) from exc
    _reset(parent)
    _range(parent.GetAxis(SHARED_ZLL_AXIS["pt"]), low, high)
    dimensions = (
        SHARED_ZLL_AXIS["sv"],
        SHARED_ZLL_AXIS[mapping["rank_axis"]],
        SHARED_ZLL_AXIS["score"],
        SHARED_ZLL_AXIS["status"],
    )
    axes = {"sv": 0, "rank": 1, "score": 2, "status": 3}
    if not is_data:
        dimensions += (SHARED_ZLL_AXIS["flavour"],)
        axes["flavour"] = 4
    reduced = _projection_nd(parent, dimensions, f"Zll {physical_tagger}")
    _reset(parent)
    return reduced, axes


def _shared_zll_raw_reduced_parent(
    parent,
    low: float,
    high: float,
    is_data: bool,
    physical_tagger: str,
):
    """Reduce the dedicated raw-GN2 source for one physical rank."""
    try:
        mapping = ZLL_PHYSICAL_TAGGERS[require_zll_physical_tagger(physical_tagger)]
    except (KeyError, ValueError) as exc:
        raise ValueError(f"Unsupported Zll physical tagger {physical_tagger!r}") from exc
    _reset(parent)
    _range(parent.GetAxis(RAW_ZLL_AXIS["pt"]), low, high)
    dimensions = (
        RAW_ZLL_AXIS["sv"],
        RAW_ZLL_AXIS[mapping["rank_axis"]],
        RAW_ZLL_AXIS["raw_b"],
        RAW_ZLL_AXIS["status"],
    )
    axes = {"sv": 0, "rank": 1, "raw_b": 2, "status": 3}
    if not is_data:
        dimensions += (RAW_ZLL_AXIS["flavour"],)
        axes["flavour"] = 4
    reduced = _projection_nd(parent, dimensions, f"Zll {physical_tagger} raw GN2")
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


def _zll_raw_gn2_category_range(reduced, axes, category: str, threshold: float) -> None:
    """Select one exhaustive raw-GN2 category with explicit status handling."""
    status = reduced.GetAxis(axes["status"])
    raw = reduced.GetAxis(axes["raw_b"])
    if category == "invalid":
        status.SetRange(_value_bin(status, 1), _value_bin(status, 5))
        return
    _value(status, 0)
    if category == "low":
        # Include valid underflow in the lower category.  The upper edge is
        # exact and exclusive, as for all maintained pT/rank projections.
        first = 0
        last = _matching_raw_edge_bin(raw, threshold, upper=True)
        raw.SetRange(first, last)
        return
    if category == "high":
        first = _matching_raw_edge_bin(raw, threshold, upper=False)
        raw.SetRange(first, int(raw.GetNbins()) + 1)
        return
    raise ValueError(f"Unknown raw-GN2 category {category!r}")


def _zll_raw_gn2_category_token(category: str, threshold: float) -> str:
    """Return the stable Fit/Postprocess token for an internal raw category."""
    token = f"{abs(float(threshold)):g}".replace(".", "p")
    try:
        return {
            "low": f"GN2lt{token}",
            "high": f"GN2ge{token}",
            "invalid": f"GN2invalid{token}",
        }[category]
    except KeyError as exc:
        raise ValueError(f"Unknown raw-GN2 category {category!r}") from exc


def _matching_raw_edge_bin(axis, value: float, *, upper: bool) -> int:
    """Resolve a raw-b edge without importing projection-core internals."""
    probe = float(value)
    if upper:
        probe = probe
    selected = int(axis.FindFixBin(probe))
    for candidate in (selected - 1, selected, selected + 1):
        if not 1 <= candidate <= int(axis.GetNbins()):
            continue
        edge = float(axis.GetBinUpEdge(candidate) if upper else axis.GetBinLowEdge(candidate))
        if abs(edge - float(value)) <= 1.0e-9:
            return candidate
    raise RuntimeError(f"Exact raw-GN2 edge {value:g} is unavailable")


def _project_zll_raw_category(reduced, axes, interval_rank, flavour_code, category, threshold, is_data):
    _reset(reduced)
    _value(reduced.GetAxis(axes["rank"]), interval_rank)
    if not is_data:
        _set_zll_flavour(reduced.GetAxis(axes["flavour"]), flavour_code)
    _zll_raw_gn2_category_range(reduced, axes, category, threshold)
    projected = reduced.Projection(axes["sv"])
    projected.SetDirectory(0)
    return projected


def _write_zll_raw_children_from_reduced(
    destination,
    reduced,
    axes,
    low: float,
    high: float,
    raw_splits,
    is_data: bool,
    *,
    physical_tagger: str,
    scheme_name: str,
) -> int:
    """Write optional raw nominal-GN2 children while retaining the parent."""
    written = 0
    for split in raw_splits:
        if scheme_name not in getattr(split, "pt_schemes", ("native", "common")):
            continue
        categories = (
            ("low", "high", "invalid")
            if split.invalid in {"separate", "omit_if_zero"}
            else ("low", "high")
        )
        parent_labels = zll_pcbt_interval_labels(split.parents)
        for parent_label in parent_labels:
            interval = next(item for item in ZLL_PCBT_INTERVALS if item.label == parent_label)
            for flavour_code, flavour in _zll_flavours(is_data):
                suffix = "" if flavour is None else f"_{flavour}"
                child = (
                    f"Zll_basic_final_{physical_tagger}_passPCBTWP{interval.pass_wp}"
                    f"_{split.name}{suffix}"
                )
                for category in categories:
                    projected = _project_zll_raw_category(
                        reduced, axes, interval.rank, flavour_code,
                        category, split.threshold, is_data,
                    )
                    if category == "invalid" and split.invalid == "omit_if_zero":
                        _assert_exact_zero(
                            projected,
                            f"Zll {physical_tagger} raw-GN2 PCBT65 "
                            f"pT={low:g}-{high:g} invalid status",
                        )
                        projected.Delete()
                        continue
                    name = (
                        f"jet1_SV_mass_pt{low:g}to{high:g}_"
                        f"{_zll_raw_gn2_category_token(category, split.threshold)}_"
                        f"{split.name}_{child}"
                    )
                    _write_histogram(destination, "pTSplits", child, name, projected)
                    written += 1
    return written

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
    scheme_name: str,
) -> int:
    """Write nominal-GN2 score subdivisions of one explicit PCBT parent."""
    from selection_catalogue import require_zll_score_edge

    written = 0
    for projection in score_projections:
        if scheme_name not in getattr(projection, "pt_schemes", ("native",)):
            continue
        if projection.score != "c_vs_light":
            raise RuntimeError(
                f"Unsupported Zll production score {projection.score!r}"
            )
        for variant in projection.resolved_variants():
            for edge in variant.edges:
                require_zll_score_edge(edge)

            categories = score_category_tokens("C", variant.mode, variant.edges)
            parent_labels = zll_pcbt_interval_labels(
                variant.parents or projection.parents
            )
            for parent_label in parent_labels:
                interval = next(
                    item for item in ZLL_PCBT_INTERVALS if item.label == parent_label
                )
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
                        if (
                            "_invalid_" in f"_{category_token}_"
                            and variant.invalid == "omit_if_zero"
                        ):
                            _assert_exact_zero(
                                projected,
                                f"Zll {physical_tagger} c-vs-light "
                                f"PCBT{interval.pass_wp} pT={low:g}-{high:g} "
                                "invalid status",
                            )
                            projected.Delete()
                            continue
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
    raw_gn2_splits=(),
) -> dict[str, int]:
    'Project ordinary and auxiliary-score Zll templates from the shared parent.'
    region = SHARED_ZLL_RECO_PARENT if is_data else SHARED_ZLL_TRUTH_PARENT
    variables = SHARED_ZLL_VARIABLES if is_data else SHARED_ZLL_TRUTH_VARIABLES
    parent = _read_parent(source, region, variables)
    raw_parent = None
    if raw_gn2_splits:
        raw_region = RAW_ZLL_RECO_PARENT if is_data else RAW_ZLL_TRUTH_PARENT
        raw_variables = RAW_ZLL_VARIABLES if is_data else RAW_ZLL_TRUTH_VARIABLES
        raw_parent = _read_parent(source, raw_region, raw_variables)

    ordinary_written = 0
    score_written = 0
    raw_written = 0
    sparse_projections = 0
    try:
        for scheme in schemes:
            for low, high in zip(scheme.edges, scheme.edges[1:]):
                reduced, axes = _shared_zll_reduced_parent(
                    parent, low, high, is_data, "GN2Flip"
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

                    if score_projections:
                        score_written += _write_zll_score_children_from_reduced(
                            destination,
                            reduced,
                            axes,
                            low,
                            high,
                            score_projections,
                            is_data,
                            physical_tagger="GN2Flip",
                            scheme_name=scheme.name,
                        )
                    if raw_gn2_splits:
                        raw_reduced, raw_axes = _shared_zll_raw_reduced_parent(
                            raw_parent, low, high, is_data, "GN2Flip"
                        )
                        try:
                            raw_written += _write_zll_raw_children_from_reduced(
                                destination, raw_reduced, raw_axes, low, high,
                                raw_gn2_splits, is_data,
                                physical_tagger="GN2Flip", scheme_name=scheme.name,
                            )
                        finally:
                            raw_reduced.Delete()
                finally:
                    reduced.Delete()
    finally:
        if raw_parent:
            raw_parent.Delete()
        parent.Delete()

    return {
        "histograms": ordinary_written,
        "score_histograms": score_written,
        "raw_gn2_histograms": raw_written,
        "sparse_projections": sparse_projections,
    }


def _direct_zll(
    source,
    destination,
    schemes,
    is_data: bool,
    score_projections=(),
    raw_gn2_splits=(),
) -> dict[str, int]:
    """Project direct nominal-GN2v01 Zll templates from its rank-only parent."""
    native = [scheme for scheme in schemes if scheme.name == "native"]
    if not native:
        return {
            "histograms": 0, "score_histograms": 0,
            "raw_gn2_histograms": 0, "sparse_projections": 0,
        }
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

    parent = _read_parent(
        source,
        DIRECT_COMMON_ZLL_RECO_PARENT if is_data else DIRECT_COMMON_ZLL_TRUTH_PARENT,
        DIRECT_COMMON_ZLL_VARIABLES if is_data else DIRECT_COMMON_ZLL_TRUTH_VARIABLES,
    )
    raw_parent = None
    if raw_gn2_splits:
        raw_parent = _read_parent(
            source,
            RAW_ZLL_RECO_PARENT if is_data else RAW_ZLL_TRUTH_PARENT,
            RAW_ZLL_VARIABLES if is_data else RAW_ZLL_TRUTH_VARIABLES,
        )
    ordinary_written = 0
    score_written = 0
    raw_written = 0
    sparse_projections = 0
    try:
        for interval_index, (low, high) in enumerate(native_intervals, start=1):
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
                        scheme_name="native",
                    )
                if raw_gn2_splits:
                    raw_reduced, raw_axes = _shared_zll_raw_reduced_parent(
                        raw_parent, low, high, is_data, "GN2v01"
                    )
                    try:
                        raw_written += _write_zll_raw_children_from_reduced(
                            destination, raw_reduced, raw_axes, low, high,
                            raw_gn2_splits, is_data,
                            physical_tagger="GN2v01", scheme_name="native",
                        )
                    finally:
                        raw_reduced.Delete()
            finally:
                reduced.Delete()
    finally:
        if raw_parent:
            raw_parent.Delete()
        parent.Delete()

    return {
        "histograms": ordinary_written,
        "score_histograms": score_written,
        "raw_gn2_histograms": raw_written,
        "sparse_projections": sparse_projections,
    }


def _direct_zll_common(
    source,
    destination,
    schemes,
    is_data: bool,
    score_projections=(),
    raw_gn2_splits=(),
) -> dict[str, int]:
    """Project direct nominal-GN2 templates on the configured common pT grid.

    This parent retains the physical nominal rank and auxiliary CvsLight score
    without requiring a GN2Flip rank, so nominal-only samples use the same
    exact [low, high) projection contract as samples with Flip inputs.
    """
    common = [scheme for scheme in schemes if scheme.name == "common"]
    if not common:
        return {
            "histograms": 0, "score_histograms": 0,
            "raw_gn2_histograms": 0, "sparse_projections": 0,
        }
    if len(common) != 1:
        raise RuntimeError(
            "Direct common-pT projection requires exactly one pt_schemes.common entry"
        )
    common = common[0]
    parent = _read_parent(
        source,
        DIRECT_COMMON_ZLL_RECO_PARENT if is_data else DIRECT_COMMON_ZLL_TRUTH_PARENT,
        DIRECT_COMMON_ZLL_VARIABLES if is_data else DIRECT_COMMON_ZLL_TRUTH_VARIABLES,
    )
    raw_parent = None
    if raw_gn2_splits:
        raw_parent = _read_parent(
            source,
            RAW_ZLL_RECO_PARENT if is_data else RAW_ZLL_TRUTH_PARENT,
            RAW_ZLL_VARIABLES if is_data else RAW_ZLL_TRUTH_VARIABLES,
        )
    ordinary_written = 0
    score_written = 0
    raw_written = 0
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
                        scheme_name="common",
                    )
                if raw_gn2_splits:
                    raw_reduced, raw_axes = _shared_zll_raw_reduced_parent(
                        raw_parent, low, high, is_data, "GN2v01"
                    )
                    try:
                        raw_written += _write_zll_raw_children_from_reduced(
                            destination, raw_reduced, raw_axes, low, high,
                            raw_gn2_splits, is_data,
                            physical_tagger="GN2v01", scheme_name="common",
                        )
                    finally:
                        raw_reduced.Delete()
            finally:
                reduced.Delete()
    finally:
        if raw_parent:
            raw_parent.Delete()
        parent.Delete()

    return {
        "histograms": ordinary_written,
        "score_histograms": score_written,
        "raw_gn2_histograms": raw_written,
        "sparse_projections": sparse_projections,
    }
