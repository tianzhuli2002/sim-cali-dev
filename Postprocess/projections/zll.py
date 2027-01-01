"""Zll compact-parent projections."""

from __future__ import annotations

from projections.core import (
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

ZLL_PHYSICAL_TAGGERS = {
    tagger: {
        "rank_axis": "flip_rank" if tagger == "GN2Flip" else "nominal_rank",
        "rank_variable": ZLL_PHYSICAL_RANK_AXES[tagger],
        "output_token": tagger,
    }
    for tagger in CANONICAL_ZLL_PHYSICAL_TAGGERS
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


def zll_parent_name(name: str, pt_bin, balanced_pt_bins=()) -> str:
    """The fit parent of one pT bin: its balanced-selection twin for the bins of balanced_pt_bins."""
    if tuple(pt_bin) not in balanced_pt_bins:
        return name
    kind = "Reco" if name.endswith("Reco") else "Truth"
    return name.removesuffix(kind) + "Balanced" + kind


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
) -> dict[str, int]:
    'Project ordinary and auxiliary-score Zll templates from the shared parent.'
    region = SHARED_ZLL_RECO_PARENT if is_data else SHARED_ZLL_TRUTH_PARENT
    variables = SHARED_ZLL_VARIABLES if is_data else SHARED_ZLL_TRUTH_VARIABLES
    parent = _read_parent(source, region, variables)

    ordinary_written = 0
    score_written = 0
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
    scheme_name="native",
    balanced_pt_bins=(),
) -> dict[str, int]:
    """Project direct nominal-GN2v01 Zll templates on one configured pT scheme (native or common)."""
    selected = [scheme for scheme in schemes if scheme.name == scheme_name]
    if not selected:
        return {"histograms": 0, "score_histograms": 0, "sparse_projections": 0}
    if len(selected) != 1:
        raise RuntimeError(
            f"Direct Zll projection requires exactly one pt_schemes.{scheme_name} entry"
        )
    intervals = tuple(zip(selected[0].edges, selected[0].edges[1:]))
    if scheme_name == "native" and intervals != tuple(ZLL_NATIVE_PT_INTERVALS):
        raise RuntimeError(
            "Direct Zll projection requires the authoritative native pT intervals "
            f"{tuple(ZLL_NATIVE_PT_INTERVALS)}, got {intervals}"
        )

    base = DIRECT_COMMON_ZLL_RECO_PARENT if is_data else DIRECT_COMMON_ZLL_TRUTH_PARENT
    variables = DIRECT_COMMON_ZLL_VARIABLES if is_data else DIRECT_COMMON_ZLL_TRUTH_VARIABLES
    parents = {}
    for pt_bin in intervals:
        parent_name = zll_parent_name(base, pt_bin, balanced_pt_bins)
        if parent_name not in parents:
            parents[parent_name] = _read_parent(source, parent_name, variables)
    ordinary_written = 0
    score_written = 0
    sparse_projections = 0
    try:
        for low, high in intervals:
            reduced, axes = _direct_zll_common_reduced_parent(
                parents[zll_parent_name(base, (low, high), balanced_pt_bins)], low, high, is_data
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
                        scheme_name=scheme_name,
                    )
            finally:
                reduced.Delete()
    finally:
        for parent in parents.values():
            parent.Delete()

    return {
        "histograms": ordinary_written,
        "score_histograms": score_written,
        "sparse_projections": sparse_projections,
    }
