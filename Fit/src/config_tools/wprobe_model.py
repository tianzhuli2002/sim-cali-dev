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
OPTIONAL_EXTRA_PAIRS = ("cc", "bc", "cb", "bb")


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
        return _append_extra_pair_specs(specs, settings, native)
    if settings.composition_model in {"one_charm_ratio", "ordered_one_charm_ratio", "total_preserving_r1c"}:
        for leading, subleading in native_pair_cells(native):
            specs.append(WFactorSpec(
                pair_factor_name(leading, subleading),
                "Norm_W_recoPair",
                tuple((pair, leading, subleading) for pair in FACTORISED_PAIRS),
                setting=settings.setting("pair"),
            ))

        if settings.composition_model == "total_preserving_r1c":
            if settings.charm_pt_bins is not None:
                raise ValueError("Inclusive R1c cannot use charm-pT groups without defining ll allocation")
            if settings.setting("one_charm").mode == "gaussian":
                raise ValueError("R1c study does not permit Gaussian priors")
            specs.append(WFactorSpec(
                "Ratio_W_1c", "Ratio_W_1c",
                tuple((pair, leading, subleading) for pair in ("lc", "cl")
                      for leading, subleading in native_pair_cells(native)),
                setting=settings.setting("one_charm"),
            ))
        else:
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
        return _append_extra_pair_specs(specs, settings, native)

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
        return _append_extra_pair_specs(specs, settings, native)

    raise ValueError(
        "Unsupported W-probe rate/composition model "
        f"{settings.rate_model}/{settings.composition_model}"
    )


def _append_extra_pair_specs(specs, settings, native):
    """Append explicitly requested physical pair/cell factors.

    These factors deliberately attach only to their own ordered physical
    pair and pT cell.  They are composition-study directions, not a second
    source of the shared tagging factors.
    """
    extra_pairs = tuple(getattr(settings, "extra_pairs", ()))
    invalid = [pair for pair in extra_pairs if pair not in OPTIONAL_EXTRA_PAIRS]
    if invalid:
        raise ValueError(f"Unsupported W-probe extra pair(s): {invalid}")
    if len(set(extra_pairs)) != len(extra_pairs):
        raise ValueError("W-probe extra_pairs must not contain duplicates")
    for pair in extra_pairs:
        for leading, subleading in native_pair_cells(native):
            specs.append(WFactorSpec(
                independent_pair_factor_name(pair, leading, subleading),
                f"Norm_W_{pair}",
                ((pair, leading, subleading),),
                setting=settings.setting("extra_pair"),
            ))
    return tuple(specs)


def active_factorised_pairs(settings) -> tuple[str, ...]:
    if settings.composition_model not in {"one_charm_ratio", "ordered_one_charm_ratio"}:
        raise ValueError(
            "W factor specifications require a one-charm composition model"
        )
    return FACTORISED_PAIRS


def total_preserving_weights(light: float, charm: float, ratio: float) -> tuple[float, float]:
    """Tag-selected, before probe-SF ll and (lc,cl) weights; the complete native-cell total is fixed."""
    import math
    if not all(math.isfinite(x) and x > 0 for x in (light, charm, ratio)):
        raise ValueError(f"R1c requires positive finite L,C,r: L={light}, C={charm}, r={ratio}")
    denominator = light + ratio * charm
    common = (light + charm) / denominator
    return common, ratio * common


def _tag_pair_ranks(tag_pairs):
    if tag_pairs is None:
        ranks = ("100", "90", "85", "77", "70", "65")
        return tuple((first, second) for first in ranks for second in ranks)
    allowed = {"100", "90", "85", "77", "70", "65"}
    result = []
    for label in tag_pairs:
        pieces = str(label).split("x")
        if len(pieces) != 2 or any(piece not in allowed for piece in pieces):
            raise ValueError(f"Invalid exact W-probe tag pair {label!r}")
        result.append((pieces[0], pieces[1]))
    if not result or len(set(result)) != len(result):
        raise ValueError("A scoped R1c requires unique exact W-probe tag pairs")
    return tuple(result)


def complete_parent_records(args, pair, leading, subleading, *, tag_pairs=None):
    """All six-by-six ordinary PCBT source parents, independent of fit children.

    Postprocess retains these parent histograms alongside replacements.  The
    denominator is the full nominal W template mixture before fitted probe tagging factors, and
    must not change when an observation or support omission changes.
    """
    from . import line_filler, sample_renderer
    if set(map(str, args.working_points)) != {"90", "85", "77", "70", "65"}:
        raise ValueError("R1c complete marginal requires all six physical PCBT ranks")
    template = next(block for block in sample_renderer._wprobe_templates()
                    if block["Sample"] == f"clenh_2B_{pair}")
    pt_suffix = f"_ptW1_{leading[0]}to{leading[1]}_ptW2_{subleading[0]}to{subleading[1]}"
    base = template["HistoNames"].replace("SV_mass", "SV_mass" + pt_suffix)
    base = line_filler.fill_line(base, args, "90")
    return [{"histogram_path": line_filler.fill_line_PCBT(base, args, wp1=a, wp2=b)}
            for a, b in _tag_pair_ranks(tag_pairs)]


def total_preserving_cell_points(args, leading, subleading, source_kind="nominal"):
    from . import fit_yield_contract, normfactor_policy
    from . import samples_utils
    sources = samples_utils.resolve_yield_source_samples(
        args, "ttbar_sl", source_kind=source_kind, with_run_tag=True
    )
    if not sources or len(set(sources)) != len(sources):
        raise ValueError(f"R1c requires explicit unique {source_kind} W template sources: {sources}")
    points = {}
    tag_pairs = getattr(getattr(args, "wprobe_norms", None), "one_charm_tag_pairs", None)
    for pair in FACTORISED_PAIRS:
        records = complete_parent_records(
            args, pair, leading, subleading, tag_pairs=tag_pairs
        )
        values = [fit_yield_contract.sum_histogram_records(args, sample, records) for sample in sources]
        points[pair] = (sum(x[0] for x in values), sum(x[1] for x in values))
    light, charm = points["ll"][0], points["lc"][0] + points["cl"][0]
    total_preserving_weights(light, charm, 1.0)
    return points


def build_total_preserving_corrections(args, sample_blocks=None):
    """Common inverse denominator; the primitive r multiplies only lc/cl."""
    from . import fit_yield_contract
    factors = []
    for leading, subleading in native_pair_cells(intervals_from_edges(args.wprobe_norms.pair_pt_bins)):
        points = total_preserving_cell_points(args, leading, subleading)
        light, charm = points["ll"][0], points["lc"][0] + points["cl"][0]
        fraction = charm / (light + charm)
        attachments = tuple((pair, leading, subleading) for pair in FACTORISED_PAIRS)
        records = fit_yield_contract.wprobe_attachment_records(args, attachments, sample_blocks=sample_blocks)
        tag_pairs = args.wprobe_norms.one_charm_tag_pairs
        if tag_pairs is not None:
            prefixes = tuple(
                f"clenh_PCBT{first}_PCBT{second}_"
                for first, second in _tag_pair_ranks(tag_pairs)
            )
            records = [
                record for record in records
                if any(str(record["sample_block"]).startswith(prefix) for prefix in prefixes)
            ]
            roles_by_parent = {
                label: {
                    role
                    for record in records
                    if str(record["sample_block"]).startswith(
                        f"clenh_PCBT{label.split('x')[0]}_PCBT{label.split('x')[1]}_"
                    )
                    for role in FACTORISED_PAIRS
                    if f"_{role}_" in str(record["sample_block"])
                }
                for label in tag_pairs
            }
            incomplete = {
                label: sorted(set(FACTORISED_PAIRS) - roles)
                for label, roles in roles_by_parent.items()
                if set(roles) != set(FACTORISED_PAIRS)
            }
            if incomplete:
                raise RuntimeError(
                    "Scoped total-preserving R1c is missing ll/lc/cl template attachments: "
                    f"{incomplete}"
                )
        if not records:
            raise RuntimeError("Total-preserving R1c has no fitted W-template attachments")
        factors.append({
            "NormFactor": f"R1cDenominator_lead{leading[0]}_{leading[1]}_sub{subleading[0]}_{subleading[1]}",
            "Nominal": 1.0, "Min": 0.0, "Max": 1000.0,
            "Expression": f"1/(1-({fraction:.17g})+Ratio_W_1c*({fraction:.17g})):Ratio_W_1c",
            "Samples": ", ".join(sorted({row["sample_block"] for row in records})),
        })
    return factors
