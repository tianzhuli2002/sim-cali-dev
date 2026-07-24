"""Canonical pT interval selection for ROOT histogram axes.

Production intervals are strict half-open ranges ``[low, high)``. Both edges
must coincide with visible axis edges and underflow/overflow are excluded.
Overflow inclusion is available only through the explicit ``include_overflow``
argument; such an interval must be labelled ``toinf`` by its caller.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Sequence


DEFAULT_EDGE_TOLERANCE = 1e-9


class IntervalError(ValueError):
    """Raised when a requested interval cannot be represented by an axis."""


@dataclass(frozen=True)
class IntervalSelection:
    first_bin: int
    last_bin: int
    include_overflow: bool = False


def axis_edges(axis) -> tuple[float, ...]:
    """Return all visible ROOT axis edges without importing ROOT."""
    nbins = int(axis.GetNbins())
    if nbins <= 0:
        raise IntervalError("axis has no visible bins")
    edges = [float(axis.GetBinLowEdge(index)) for index in range(1, nbins + 1)]
    edges.append(float(axis.GetBinUpEdge(nbins)))
    return tuple(edges)


def _edge_index(edges: Sequence[float], value: float, tolerance: float) -> int | None:
    scale = max(1.0, abs(value))
    for index, edge in enumerate(edges):
        if abs(float(edge) - value) <= tolerance * scale:
            return index
    return None


def select_interval(
    edges: Sequence[float],
    low: float,
    high: float,
    *,
    include_overflow: bool = False,
    tolerance: float = DEFAULT_EDGE_TOLERANCE,
) -> IntervalSelection:
    """Resolve one interval to one-based ROOT bins.

    In strict mode both requested values must be real axis edges. Explicit
    overflow mode keeps the lower edge exact and selects through ROOT overflow;
    it is intended only for named legacy/debug workflows.
    """
    values = tuple(float(edge) for edge in edges)
    low = float(low)
    high = float(high)
    if len(values) < 2:
        raise IntervalError("axis needs at least two edges")
    if not all(math.isfinite(value) for value in (*values, low, high)):
        raise IntervalError("axis and requested interval edges must be finite")
    if any(right <= left for left, right in zip(values[:-1], values[1:])):
        raise IntervalError("axis edges must be strictly increasing")
    if high <= low:
        raise IntervalError(f"interval must satisfy low < high; got [{low}, {high})")

    low_index = _edge_index(values, low, tolerance)
    if low_index is None or low_index >= len(values) - 1:
        raise IntervalError(f"lower edge {low:g} is not a visible axis edge")

    if include_overflow:
        # ``high`` is the finite configured boundary replaced by infinity.
        # Explicit open selection is [low, +inf), independent of axis xmax.
        return IntervalSelection(low_index + 1, len(values), True)

    high_index = _edge_index(values, high, tolerance)
    if high_index is None:
        raise IntervalError(f"upper edge {high:g} is not an axis edge")
    if high_index <= low_index:
        raise IntervalError(f"interval [{low:g}, {high:g}) selects no visible bins")
    return IntervalSelection(low_index + 1, high_index, False)


def select_root_axis_interval(
    axis,
    low: float,
    high: float,
    *,
    include_overflow: bool = False,
    tolerance: float = DEFAULT_EDGE_TOLERANCE,
) -> IntervalSelection:
    return select_interval(
        axis_edges(axis),
        low,
        high,
        include_overflow=include_overflow,
        tolerance=tolerance,
    )
