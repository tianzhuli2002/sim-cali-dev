"""Central policy for optional one-dimensional NormFactor pT grouping."""

from __future__ import annotations

def fine_intervals(jet_pt: dict) -> tuple[tuple[int, int], ...]:
    intervals = tuple((int(value[0]), int(value[1])) for value in jet_pt.values())
    if not intervals:
        raise ValueError("[jet_pt] must contain at least one pT interval")
    if any(high <= low for low, high in intervals):
        raise ValueError(f"Invalid [jet_pt] intervals: {intervals}")
    if any(right[0] != left[1] for left, right in zip(intervals, intervals[1:])):
        raise ValueError(
            "[jet_pt] must be contiguous for NormFactor pT grouping: "
            f"{intervals}"
        )
    return intervals


def intervals_for(args, family: str) -> tuple[tuple[int, int], ...]:
    """Return the explicit physical pT grouping for one topology family."""
    if family.startswith("blep_"):
        return tuple(zip(args.blep_norms.pt_bins(family[-1])[:-1], args.blep_norms.pt_bins(family[-1])[1:]))
    return fine_intervals(args.jet_pt)


def fine_children(args, family: str, merged: tuple[int, int]) -> tuple[tuple[int, int], ...]:
    children = tuple(
        interval for interval in fine_intervals(args.jet_pt)
        if merged[0] <= interval[0] and interval[1] <= merged[1]
    )
    if not children or children[0][0] != merged[0] or children[-1][1] != merged[1]:
        raise ValueError(f"Merged interval {merged} has no exact fine children for {family}")
    return children
