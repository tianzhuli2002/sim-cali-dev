"""The explicit HyPER W-probe normalisation models.

The model token is deliberately part of the physics configuration.  The
``shared_ll_lc_cl`` and ``factorised_one_charm`` models remain the maintained
reference choices; the role-separated and independent models are study
endpoints used to test whether the reconstructed W-composition discrepancy is
missing from (or degenerate with) that reference model.
"""

from __future__ import annotations

from dataclasses import dataclass

from .fit_settings import ParameterSetting


@dataclass(frozen=True)
class WFactorSpec:
    name: str
    family: str
    attachments: tuple[tuple[str, tuple[int, int], tuple[int, int]], ...]
    merged_interval: tuple[int, int] | None = None
    setting: ParameterSetting | None = None


FACTORISED_PAIRS = ("ll", "lc", "cl")
DIRECT_BOTTOM_PAIRS = ("lb", "bl")
# One rate factor on every W bb-pair template (all PCBT pairs, raw-GN2
# children and W1/W2 pT cells).  It is the tt + b-jets population rate that
# the reference model leaves at its MC prediction.
GLOBAL_BB_FACTOR = "Norm_W_bb"
# One rate factor on every W pair with one bottom and one charm candidate (cb
# and bc, all PCBT pairs, raw-GN2 children and W1/W2 pT cells).  These pairs
# carry no normalisation in the reference model; the collision data need
# about 1.37 +- 0.08.
GLOBAL_CB_FACTOR = "Norm_W_cb"


def native_pt_bins(jet_pt: dict) -> tuple[tuple[int, int], ...]:
    bins = tuple((int(value[0]), int(value[1])) for value in jet_pt.values())
    if not bins:
        raise ValueError("The W-probe pT grid must contain at least one bin")
    for index, (low, high) in enumerate(bins):
        if low >= high:
            raise ValueError(f"Invalid W-probe pT interval [{low}, {high})")
        if index and bins[index - 1][1] != low:
            raise ValueError(
                "W-probe pT intervals must be ordered and contiguous; "
                f"got {bins[index - 1]} followed by {(low, high)}"
            )
    return bins


def intervals_from_edges(edges) -> tuple[tuple[int, int], ...]:
    return tuple((int(low), int(high)) for low, high in zip(edges[:-1], edges[1:]))


def fine_bins_in_interval(native_bins, interval):
    low, high = interval
    children = tuple(pair for pair in native_bins if pair[0] >= low and pair[1] <= high)
    if not children or children[0][0] != low or children[-1][1] != high:
        raise ValueError(f"Merged W-probe interval {interval} has incomplete native support")
    return children


def native_pair_cells(native_bins):
    """Return physical (higher-pT W1, lower-pT W2) native cells."""
    return tuple(
        (leading, subleading)
        for leading_index, leading in enumerate(native_bins)
        for subleading_index, subleading in enumerate(native_bins)
        if leading_index >= subleading_index
    )


def pair_factor_name(leading, subleading):
    return (
        f"Norm_W_recoPair_lead{leading[0]}_{leading[1]}_"
        f"sub{subleading[0]}_{subleading[1]}"
    )


def charm_factor_name(interval):
    return f"Ratio_W_1c_c{interval[0]}_{interval[1]}"


def role_charm_factor_name(role: str, interval) -> str:
    """Name one role-specific one-charm ratio.

    ``role`` is the reconstructed ordered pair (``lc`` or ``cl``), not a
    truth flavour.  Keeping it in the name makes the additional model
    direction explicit in generated configs and diagnostic plots.
    """
    if role not in ("lc", "cl"):
        raise ValueError(f"Unsupported one-charm role {role!r}")
    return f"Ratio_W_{role}_c{interval[0]}_{interval[1]}"


def independent_pair_factor_name(pair, leading, subleading):
    return (
        f"Norm_W_{pair}_{leading[0]}_{leading[1]}_"
        f"{subleading[0]}_{subleading[1]}"
    )


def factor_specs(settings) -> tuple[WFactorSpec, ...]:
    """Return every W-probe NF and its exact physical flavour attachments."""
    native = intervals_from_edges(settings.pair_pt_bins)
    specs = []
    if settings.rate_model == "per_pt_pair" and settings.composition_model == "fixed":
        for leading, subleading in native_pair_cells(native):
            pt = f"{leading[0]}_{leading[1]}_{subleading[0]}_{subleading[1]}"
            specs.append(WFactorSpec(
                f"Norm_W_lcl_{pt}", "Norm_W_lcl",
                tuple((pair, leading, subleading) for pair in FACTORISED_PAIRS),
                setting=settings.setting("lcl"),
            ))
            for pair in DIRECT_BOTTOM_PAIRS:
                specs.append(WFactorSpec(
                    f"Norm_W_{pair}_{pt}", f"Norm_W_{pair}",
                    ((pair, leading, subleading),),
                    setting=settings.setting(pair),
                ))
        return _append_global_pair_specs(specs, settings, native)
    if settings.composition_model in {"one_charm_ratio", "ordered_one_charm_ratio"}:
        for leading, subleading in native_pair_cells(native):
            specs.append(WFactorSpec(
                pair_factor_name(leading, subleading),
                "Norm_W_recoPair",
                tuple((pair, leading, subleading) for pair in FACTORISED_PAIRS),
                setting=settings.setting("pair"),
            ))

        if settings.charm_pt_bins is None:
            raise ValueError(
                f"W composition model {settings.composition_model!r} requires charm_pt_bins"
            )
        roles = ("lc", "cl") if settings.composition_model == "ordered_one_charm_ratio" else ("lcl",)
        for role in roles:
            for interval in intervals_from_edges(settings.charm_pt_bins):
                charm_children = set(fine_bins_in_interval(native, interval))
                pair_roles = (role,) if role in ("lc", "cl") else ("lc", "cl")
                attachments = tuple(
                    (pair, leading, subleading)
                    for pair in pair_roles
                    for leading, subleading in native_pair_cells(native)
                    if (subleading if pair == "lc" else leading) in charm_children
                )
                if role == "lcl":
                    name, family, policy = charm_factor_name(interval), "Ratio_W_1c", "one_charm"
                else:
                    name, family, policy = role_charm_factor_name(role, interval), f"Ratio_W_{role}", role
                specs.append(WFactorSpec(
                    name, family, attachments, interval, settings.setting(policy),
                ))
        for leading, subleading in native_pair_cells(native):
            pt = f"{leading[0]}_{leading[1]}_{subleading[0]}_{subleading[1]}"
            for pair in DIRECT_BOTTOM_PAIRS:
                specs.append(WFactorSpec(
                    f"Norm_W_{pair}_{pt}", f"Norm_W_{pair}",
                    ((pair, leading, subleading),),
                    setting=settings.setting(pair),
                ))
        return _append_global_pair_specs(specs, settings, native)

    if settings.rate_model == "per_flavour_pair" and settings.composition_model == "fixed":
        # The three light/charm reconstructed compositions get independent
        # factors in each ordered W1/W2 pT cell.  Bottom-containing pairs keep
        # the existing direct-pair factors; cc/bc/cb/bb remain outside this
        # economical endpoint exactly as in the shared model.
        for leading, subleading in native_pair_cells(native):
            for pair in FACTORISED_PAIRS:
                specs.append(WFactorSpec(
                    independent_pair_factor_name(pair, leading, subleading),
                    f"Norm_W_{pair}",
                    ((pair, leading, subleading),),
                    setting=settings.setting(pair),
                ))
            pt = f"{leading[0]}_{leading[1]}_{subleading[0]}_{subleading[1]}"
            for pair in DIRECT_BOTTOM_PAIRS:
                specs.append(WFactorSpec(
                    f"Norm_W_{pair}_{pt}", f"Norm_W_{pair}",
                    ((pair, leading, subleading),),
                    setting=settings.setting(pair),
                ))
        return _append_global_pair_specs(specs, settings, native)

    raise ValueError(
        "Unsupported W-probe rate/composition model "
        f"{settings.rate_model}/{settings.composition_model}"
    )


def _append_global_pair_specs(specs, settings, native):
    """Append the global W bb rate and the one cb rate shared by the cb and bc pairs."""
    if "bb" in settings.policies:
        specs.append(WFactorSpec(
            GLOBAL_BB_FACTOR, GLOBAL_BB_FACTOR,
            tuple(("bb", leading, subleading) for leading, subleading in native_pair_cells(native)),
            setting=settings.policies["bb"],
        ))
    if "cb" in settings.policies:
        specs.append(WFactorSpec(
            GLOBAL_CB_FACTOR, GLOBAL_CB_FACTOR,
            tuple((pair, leading, subleading) for pair in ("cb", "bc")
                  for leading, subleading in native_pair_cells(native)),
            setting=settings.policies["cb"],
        ))
    return tuple(specs)


def active_factorised_pairs(settings) -> tuple[str, ...]:
    if settings.composition_model not in {"one_charm_ratio", "ordered_one_charm_ratio"}:
        raise ValueError(
            "W factor specifications require a one-charm composition model"
        )
    return FACTORISED_PAIRS
