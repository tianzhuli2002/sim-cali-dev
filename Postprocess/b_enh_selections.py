"""Postprocess access to the canonical ttbar b-enhanced selections."""

from __future__ import annotations

from typing import Iterable

from selection_catalogue import (
    BUILT_DERIVED_TOKENS,
    SELECTIONS,
    DerivedSelection,
    WMAX_WP_THRESHOLDS,
    wmax_partition_categories,
)


BEnhSelection = DerivedSelection
WP_THRESHOLDS = {
    selection.wp_rank: selection.w_max_lt
    for selection in SELECTIONS.values()
    if selection.wp_rank is not None
}
# The currently produced compact six-dimensional parent has exact raw-score
# edges at WP90 and WP77.  WP85 remains a valid catalogue setting, but cannot
# be projected directly until FastFrames is reproduced with -0.378 as an axis
# edge; no nearest-bin approximation is permitted.
DIRECT_WMAX_PARTITION_WPS = ("90", "77")


def built_wmax_categories(partitions):
    """Return only the explicitly configured direct-projection categories."""
    categories = {}
    for partition in partitions:
        unsupported = sorted(set(partition) - set(DIRECT_WMAX_PARTITION_WPS))
        if unsupported:
            raise ValueError(
                "WMax partition boundary is not an exact raw-score parent edge: "
                + ", ".join(f"WP{wp}" for wp in unsupported)
            )
        for category in wmax_partition_categories(partition):
            existing = categories.get(category.token)
            if existing is not None and existing != category:
                raise ValueError(f"Colliding WMax category token {category.token}")
            categories[category.token] = category
    return categories


def all_selections() -> dict[str, BEnhSelection]:
    """Return baseline and derived selections in canonical order."""
    return dict(SELECTIONS)


def derived_selections() -> dict[str, BEnhSelection]:
    """Return every non-baseline selection used by diagnostics."""
    return {token: value for token, value in SELECTIONS.items() if token != "base"}


def built_selections() -> dict[str, BEnhSelection]:
    """Return the exact derived selections projected into ``splitByPt``."""
    return {token: SELECTIONS[token] for token in BUILT_DERIVED_TOKENS}


def require_axis_edges(selection: BEnhSelection, axis_edges: Iterable[float]) -> None:
    edges = tuple(float(edge) for edge in axis_edges)
    required = (
        selection.bhad_gt,
        selection.w_min_lt,
        selection.w_max_lt,
        selection.mult3_gt,
    )
    for threshold in required:
        if threshold is not None and threshold not in edges:
            raise ValueError(
                f"selection {selection.token!r} threshold {threshold:g} "
                "is not an exact parent-axis edge"
            )
