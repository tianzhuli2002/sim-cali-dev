"""Small read-only primitives shared by charm/light score diagnostics."""

from __future__ import annotations

import math

from diagnostics.weighted import WeightedCount


W_LIGHT = frozenset({"ll"})
W_ONE_CHARM = frozenset({"lc", "cl"})
W_CC = frozenset({"cc"})
W_BOTTOM = frozenset({"lb", "bl", "cb", "bc", "bb"})


def effective_statistics(sumw: float, sumw2: float) -> float:
    """Return the signed-weight effective statistics convention."""
    return WeightedCount(float(sumw), float(sumw2)).neff


def split_migration_percent(nominal_high: float, nominal_low: float,
                            alternative_high: float,
                            alternative_low: float) -> float:
    """Return 100*((H/L)_alt/(H/L)_nom-1), invariant to sample scale."""
    values = (nominal_high, nominal_low, alternative_high, alternative_low)
    if not all(math.isfinite(value) and value > 0.0 for value in values):
        return math.nan
    return 100.0 * (
        (alternative_high / alternative_low)
        / (nominal_high / nominal_low)
        - 1.0
    )


def w_flavour_group(flavour: str) -> str:
    if flavour in W_LIGHT:
        return "ll"
    if flavour in W_ONE_CHARM:
        return "1c"
    if flavour in W_CC:
        return "cc"
    if flavour in W_BOTTOM:
        return "b-containing"
    return "other"

