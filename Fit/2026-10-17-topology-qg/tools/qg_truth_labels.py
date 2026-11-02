"""Producer-backed interpretation of the ATLAS PartonTruthLabelID field."""

from __future__ import annotations


ORIGINS = ("uds", "gluon", "other", "unavailable")


def parton_origin(parton_id: int, *, context: str = "") -> str:
    """Classify a raw label, failing on values outside the producer contract.

    The source decoration is -1 when no eligible ghost-associated parton is
    available and otherwise the absolute PDG ID of the selected parton.
    """
    if isinstance(parton_id, bool) or not isinstance(parton_id, int):
        raise TypeError(f"PartonTruthLabelID must be an integer, got {parton_id!r} {context}")
    if parton_id == -1:
        return "unavailable"
    if parton_id == 0 or parton_id < -1:
        where = f" in {context}" if context else ""
        raise ValueError(
            f"invalid PartonTruthLabelID={parton_id}{where}; expected -1 or a nonnegative PDG ID"
        )
    if parton_id in (1, 2, 3):
        return "uds"
    if parton_id == 21:
        return "gluon"
    return "other"
