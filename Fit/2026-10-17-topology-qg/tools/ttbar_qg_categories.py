"""Producer-backed top-role categories used by ttbar q/g diagnostics."""

from __future__ import annotations


W_ROLE_MASK = (1 << 1) | (1 << 2) | (1 << 4) | (1 << 5)


def classify_top_association(status: int, role_mask: int, *, context: str = "") -> str:
    """Classify a jet using the frame's exact top-role fields."""
    if status not in (-1, 0, 1):
        raise ValueError(f"invalid top-association status={status} {context}")
    if role_mask < 0 or role_mask >= (1 << 6):
        raise ValueError(f"invalid six-role mask={role_mask} {context}")
    if status == -1:
        if role_mask:
            raise ValueError(f"unresolved top association has a nonzero role mask {context}")
        return "truth_unavailable"
    if status == 0:
        if role_mask:
            raise ValueError(f"non-top association has a nonzero role mask {context}")
        return "non_top"
    if role_mask == 0:
        raise ValueError(f"top-associated jet has no producer role bit {context}")
    return "w_associated" if role_mask & W_ROLE_MASK else "top_b_or_other"


def classify_w_pair(
    side: int,
    match_count: int,
    nonunique: bool,
    w1_index: int,
    w2_index: int,
    role_masks: list[int],
    *,
    context: str = "",
) -> tuple[str, int | None]:
    """Return 2W/1W/0W only when the upstream truth-role state is exact."""
    if match_count not in (-1, 0, 1, 2):
        raise ValueError(f"W-daughter match count outside [-1,0,1,2]: {match_count} {context}")
    if side not in (-1, 0, 1, 2, 3):
        raise ValueError(f"top-side match state outside [-1,0,1,2,3]: {side} {context}")
    if min(w1_index, w2_index) < 0 or w1_index == w2_index or max(w1_index, w2_index) >= len(role_masks):
        raise ValueError(f"invalid W-pair indices {(w1_index, w2_index)} {context}")
    if side < 0:
        return "truth_unavailable", None
    if side == 3:
        return "ambiguous_both_top_sides", None
    if side == 2:
        if match_count != 0:
            raise ValueError(f"no W-side matches but selected-pair count is {match_count} {context}")
        if any(mask & W_ROLE_MASK for mask in role_masks):
            raise ValueError(f"no-W state has a W role bit in the role mask {context}")
        return "0W", 0

    w_roles = (1, 2) if side == 0 else (4, 5)
    role_mask = (1 << w_roles[0]) | (1 << w_roles[1])
    selected = (w1_index, w2_index)
    role_matches = sum(bool(role_masks[index] & (1 << role)) for index in selected for role in w_roles)
    matched_jets = sum(bool(role_masks[index] & role_mask) for index in selected)
    duplicate_daughters_on_one_jet = (
        role_matches == 2
        and matched_jets == 1
        and any(
            role_masks[index] & (1 << w_roles[0])
            and role_masks[index] & (1 << w_roles[1])
            for index in selected
        )
    )
    expected_count = -1 if duplicate_daughters_on_one_jet else role_matches
    if match_count != expected_count:
        raise ValueError(
            "W role mask does not close to wprobe_W_daughter_match_count: "
            f"side={side}, role_matches={role_matches}, selected_jets={matched_jets}, "
            f"branch_count={match_count} {context}"
        )
    if nonunique and matched_jets < 2:
        return "ambiguous_nonunique", None
    return f"{matched_jets}W", matched_jets
