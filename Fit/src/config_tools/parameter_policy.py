import itertools
import re
from typing import Optional


CANONICAL_FLAVOURS = ("b", "c", "l")
CONFIG_FLAVOUR_NAME = {"b": "b", "c": "c", "l": "light"}
REGION_NORM_PREFIX = {
    "zll": "Norm_Zll",
}
W_PROBE_FLAVOUR_COMBOS = ("ll", "lc", "cl", "cc", "lb", "bl", "cb", "bc", "bb")
W_PROBE_OVERRIDE_GROUPS = {
    # Ordered, non-overlapping grouped controls for the native Norm_W_ij basis.
    # Light-containing categories are assigned to Norm_W_l first; remaining
    # charm-containing categories to Norm_W_c; bb is the pure-b remainder.
    "Norm_W_l": ("ll", "lc", "cl", "lb", "bl"),
    "Norm_W_c": ("cc", "cb", "bc"),
    "Norm_W_b": ("bb",),
}
W_PROBE_SAMPLE_VARIANTS = {
    # fill_line_PCBT strips the historical "x" marker from 1B sample names, so
    # generated CL-enhanced samples use the canonical two-letter combination.
    combo: (combo,) for combo in W_PROBE_FLAVOUR_COMBOS
}


def check_flavour(flavour: str) -> str:
    flavour = str(flavour).strip()
    if flavour not in CANONICAL_FLAVOURS:
        raise ValueError(f"Unsupported flavour '{flavour}'")
    return flavour


def config_flavour_name(flavour: str) -> str:
    return CONFIG_FLAVOUR_NAME[check_flavour(flavour)]


def pt_label(bin_lo: int, bin_hi: int) -> str:
    return f"{bin_lo}_{bin_hi}"


def pt_suffix(bin_lo: int, bin_hi: int) -> str:
    return f"{bin_lo}{bin_hi}"


def zll_sample_pattern(
    flav_pattern: str, bin_lo: Optional[int] = None, bin_hi: Optional[int] = None
) -> str:
    """Return the unified Zll sample pattern for a flavor."""
    if bin_lo is None or bin_hi is None:
        return f"Zll_{flav_pattern}_jets*"
    return f"Zll_{flav_pattern}_jets*_{bin_lo}_{bin_hi}*"


def samples_for_zll_normfactor(
    flavour: str, bin_lo: Optional[int] = None, bin_hi: Optional[int] = None
) -> str:
    """Samples for Zll-only flavour normalization factors."""
    return zll_sample_pattern(config_flavour_name(flavour), bin_lo, bin_hi)


def zll_normfactor_name(flavour: str, bin_lo: Optional[int] = None, bin_hi: Optional[int] = None) -> str:
    flavour = check_flavour(flavour)
    name = f"{REGION_NORM_PREFIX['zll']}_{flavour}"
    if bin_lo is not None and bin_hi is not None:
        name += f"_{bin_lo}_{bin_hi}"
    return name


def zll_merged_cl_normfactor_name(bin_lo: Optional[int] = None, bin_hi: Optional[int] = None) -> str:
    name = f"{REGION_NORM_PREFIX['zll']}_cl"
    if bin_lo is not None and bin_hi is not None:
        name += f"_{bin_lo}_{bin_hi}"
    return name


def samples_for_blep_normfactor(
    flavour: str, bin_lo: int, bin_hi: int, include_split: bool = False
) -> str:
    """Samples for ttbar SL electron b-leptonic-probe normalization factors."""
    flav_name = config_flavour_name(flavour)
    samples = [
        f"{flav_name}_jets_pass_pcbt*_{bin_lo}_{bin_hi}",
        f"{flav_name}_jets_fail_{bin_lo}_{bin_hi}",
    ]
    if include_split:
        samples.append(f"{flav_name}_jets_fail_split_*_{bin_lo}_{bin_hi}")
    return ", ".join(samples)


def samples_for_w_probe_normfactor(combo: str, pt1: tuple, pt2: tuple) -> str:
    """Samples for ttbar SL muon W-probe flavour-combination NormFactors."""
    if combo not in W_PROBE_SAMPLE_VARIANTS:
        raise ValueError(f"Unsupported W-probe flavour combo '{combo}'")
    probe_pt_suffix = f"{pt_suffix(pt1[0], pt1[1])}_{pt_suffix(pt2[0], pt2[1])}"
    return ", ".join(
        f"clenh_PCBT*_PCBT*_{variant}_{probe_pt_suffix}"
        for variant in W_PROBE_SAMPLE_VARIANTS[combo]
    )


def samples_for_light_normfactor(args, bin_lo: int, bin_hi: int) -> str:
    """Samples for existing light NormFactors.

    By default these are Zll-only. A separate opt-in toggle is kept for any
    future workflow that deliberately wants the same light norm on ttbar SL.
    """
    samples = [samples_for_zll_normfactor("l", bin_lo, bin_hi)]
    if getattr(args, "apply_light_norm_factors_to_ttbar_sl", False):
        samples.append(samples_for_blep_normfactor("l", bin_lo, bin_hi))
    return ", ".join(samples)


def has_zll_normfactor_samples(args) -> bool:
    """Whether Zll flavour NormFactors have samples to act on."""
    if hasattr(args, "has_zll_samples"):
        return bool(args.has_zll_samples)
    samples_value = getattr(args, "samples", "")
    return any(
        token.strip().startswith("Zll_")
        for token in str(samples_value).split(",")
        if token.strip()
    )


def dedupe_preserve_order(items):
    seen = set()
    out = []
    for item in items:
        if item in seen:
            continue
        seen.add(item)
        out.append(item)
    return out


def pt_pairs_from_args(args):
    """Return ordered (lo, hi) pT pairs from args.jet_pt."""
    pt_pairs = []
    jet_pt = getattr(args, "jet_pt", {}) or {}
    for key in jet_pt:
        values = jet_pt[key]
        if not values:
            continue
        if isinstance(values[0], list):
            for pair in values:
                if len(pair) >= 2:
                    pt_pairs.append((pair[0], pair[1]))
        elif len(values) >= 2:
            pt_pairs.append((values[0], values[1]))

    if not pt_pairs:
        pt_pairs = [(20, 300)]
    return pt_pairs


def w_probe_pt_combinations(args):
    # cl_enhanced_*_filler names W-probe samples as ptW1_ptW2, where ptW1
    # comes from the second entry of the combinations_with_replacement tuple.
    # Keep the Norm_W pT suffix aligned with the generated sample names.
    for pt_w2, pt_w1 in itertools.combinations_with_replacement(pt_pairs_from_args(args), 2):
        yield pt_w1, pt_w2


def pcbt_wp_for_sf_param(args, jet_flavour: str, wp: str) -> str:
    """Map a PCBT WP bin to the SF parameter WP label."""
    if (
        getattr(args, "doPCBT", False)
        and getattr(args, "merge_SFl_65_70_PCBT", False)
        and jet_flavour == "l"
        and wp in ("70", "65")
    ):
        return "70"
    return wp


def should_float_flavour(args, flavour: str) -> bool:
    """Decide whether a flavour's normalization should be floated."""
    float_list = getattr(args, "float_flavour_norms_list", None)
    if float_list:
        try:
            return str(flavour) in [s.strip() for s in float_list]
        except Exception:
            return False
    if (
        str(flavour) == "l"
        and getattr(args, "float_light_norm_factors", False)
        and (
            getattr(args, "float_light_norm_factors_per_pt", True)
            or getattr(args, "float_light_norm_factors_per_wp", False)
        )
    ):
        return True
    return getattr(args, "float_flavour_norms", False)


def should_float_merged_cl(args) -> bool:
    """Return True if merged c+l Norm_cl should be floated."""
    return should_float_flavour(args, "c") or should_float_flavour(args, "l")


def fit_target(args) -> str:
    fit_model = getattr(args, "fit_model", None)
    if fit_model is not None:
        return getattr(fit_model, "fit_target", "data")
    if getattr(args, "fitasimov", False):
        return "asimov"
    if getattr(args, "fit_mode", "nominal") == "alt_mc":
        return "alt_mc"
    return "data"


def truth_reference_source_for_fit(args) -> str:
    """Resolve legacy "truth" requests to the reference available for this fit.

    In alt-MC closure, truth means generator truth ratios. In data/asimov fits,
    there is no generator truth target, so truth-like fixed SFs use the CDI
    reference instead.
    """
    return "truth" if fit_target(args) == "alt_mc" else "cdi"


def norm_reference_source(args, policy: str) -> str:
    """Resolve a fixed NormFactor policy to the source available for this fit."""
    policy = str(policy).strip().lower()
    if policy == "fix_to_truth":
        return truth_reference_source_for_fit(args)
    if policy == "fix_to_cdi":
        return "cdi"
    if policy == "fix":
        return "fixed"
    if policy.startswith("fix_to_constant:"):
        return "constant"
    if policy.startswith("constrain:"):
        return "constrain"
    if policy in {"float", "off"}:
        return policy
    raise ValueError(f"Unsupported NormFactor policy '{policy}'")


def norm_constant_value(policy: str) -> float:
    """Return the explicit value from fix_to_constant:<value>."""
    _, _, raw_value = str(policy).partition(":")
    if not raw_value:
        raise ValueError("fix_to_constant requires an explicit value, e.g. fix_to_constant:1.0")
    return float(raw_value)


def norm_nominal_from_policy(args, policy: str, truth_value) -> tuple[float, bool]:
    """Return (nominal, floating) for a region-owned NormFactor policy."""
    source = norm_reference_source(args, policy)
    if source == "float":
        return 1.0, True
    if source == "truth":
        return float(truth_value()), False
    if source == "cdi":
        return 1.0, False
    if source == "fixed":
        return 1.0, False
    if source == "constant":
        return norm_constant_value(policy), False
    if source == "off":
        return 1.0, False
    raise ValueError(f"Unsupported resolved NormFactor source '{source}'")


def norm_constraint_tau(policy: str) -> float:
    _, _, raw_value = str(policy).partition(":")
    if not raw_value:
        raise ValueError("constrain requires an explicit tau, e.g. constrain:0.05")
    tau = float(raw_value)
    if tau <= 0:
        raise ValueError("constrain:<tau> requires tau > 0")
    return tau


def parameter_overrides(args) -> dict:
    raw = getattr(args, "parameter_overrides", {}) or {}
    expanded = {}
    for name, policy in raw.items():
        if name in W_PROBE_OVERRIDE_GROUPS:
            for combo in W_PROBE_OVERRIDE_GROUPS[name]:
                expanded[f"Norm_W_{combo}"] = policy
        else:
            expanded[name] = policy
    return expanded


def ttbar_norm_policy(args, family: str, short_name: str) -> str:
    overrides = parameter_overrides(args)
    if short_name in overrides:
        return overrides[short_name]
    policies = getattr(args, "parameter_policies", {}) or {}
    if family in policies:
        return policies[family]
    if family == "Norm_W":
        return "float" if getattr(args, "float_w_probe_norm_factors", False) else "fix_to_cdi"
    if family == "Norm_bLep":
        return "float" if getattr(args, "float_blep_norm_factors", False) else "fix_to_cdi"
    return "float"


def ttbar_norm_truth_value(args, full_name: str) -> float:
    callback = getattr(args, "ttbar_norm_truth_value", None)
    if callback is None:
        return 1.0
    return float(callback(full_name))


def ttbar_norm_block_state(args, family: str, short_name: str, full_name: str) -> tuple[float, bool, Optional[float]]:
    policy = ttbar_norm_policy(args, family, short_name)
    source = norm_reference_source(args, policy)
    if source == "float":
        return 1.0, True, None
    if source == "constrain":
        return 1.0, True, norm_constraint_tau(policy)
    if source == "truth":
        return ttbar_norm_truth_value(args, full_name), False, None
    if source == "cdi":
        return 1.0, False, None
    if source == "fixed":
        return 1.0, False, None
    if source == "constant":
        return norm_constant_value(policy), False, None
    if source == "off":
        return 1.0, False, None
    raise ValueError(f"Unsupported ttbar NormFactor source '{source}'")


def ttbar_norm_is_floating_or_constrained(args, family: str, short_name: str) -> bool:
    source = norm_reference_source(args, ttbar_norm_policy(args, family, short_name))
    return source in {"float", "constrain"}


def sf_reference_source(args, flavour: str):
    flavour = check_flavour(flavour)
    if flavour in ("b", "c") and getattr(args, "fix_SFbc_to_one", False):
        return "one"
    if flavour in ("b", "c") and getattr(args, "fix_SFbc_to_cdi", False):
        return "cdi"
    if flavour == "l" and getattr(args, "fix_SFl_to_cdi", False):
        return "cdi"
    if flavour in ("b", "c") and getattr(args, "fix_SFbc_to_truth", False):
        return truth_reference_source_for_fit(args)
    if flavour == "l" and getattr(args, "fix_SFl_to_truth", False):
        return truth_reference_source_for_fit(args)
    return None


def sf_parameter_update(args, flavour: str, cdi_value, truth_value) -> dict:
    source = sf_reference_source(args, flavour)
    if source is None:
        return {}
    if source == "one":
        nominal = 1.0
    elif source == "cdi":
        nominal = cdi_value()
    elif source == "truth":
        nominal = truth_value()
    else:
        raise ValueError(f"Unsupported SF reference source '{source}'")
    return {"Nominal": float(f"{float(nominal):.6g}"), "Constant": "TRUE"}


def floating_ttbar_norm_pois(args):
    pois = []
    if not getattr(args, "use_ttbar_sl_norm_factors", False):
        return pois

    if getattr(args, "use_w_probe_norm_factors", False):
        for pt1, pt2 in w_probe_pt_combinations(args):
            pt_name = f"{pt_label(pt1[0], pt1[1])}_{pt_label(pt2[0], pt2[1])}"
            for combo in W_PROBE_FLAVOUR_COMBOS:
                short_name = f"Norm_W_{combo}"
                if ttbar_norm_is_floating_or_constrained(args, "Norm_W", short_name):
                    pois.append(f"{short_name}_{pt_name}")

    if getattr(args, "use_blep_norm_factors", False):
        for bin_lo, bin_hi in pt_pairs_from_args(args):
            for flavour in CANONICAL_FLAVOURS:
                is_constrained_charm = (
                    flavour == "c"
                    and getattr(args, "constrain_benhanced_charm_norms", False)
                )
                short_name = f"Norm_bLep_{flavour}"
                if (
                    ttbar_norm_is_floating_or_constrained(args, "Norm_bLep", short_name)
                    or is_constrained_charm
                ):
                    pois.append(f"Norm_bLep_{flavour}_{pt_label(bin_lo, bin_hi)}")

    return pois


def floating_region_flavour_norm_pois(args):
    pois = []
    policies = getattr(args, "parameter_policies", {}) or {}

    if has_zll_normfactor_samples(args) and getattr(args, "per_flavor_norm_ptbins", False):
        for bin_lo, bin_hi in pt_pairs_from_args(args):
            if getattr(args, "merge_cl_norms", False):
                if policies.get("Norm_Zll_b") == "float":
                    pois.append(zll_normfactor_name("b", bin_lo, bin_hi))
                if policies.get("Norm_Zll_c") == "float" or policies.get("Norm_Zll_l") == "float":
                    pois.append(zll_merged_cl_normfactor_name(bin_lo, bin_hi))
                continue
            for flavour in CANONICAL_FLAVOURS:
                if policies.get(f"Norm_Zll_{flavour}") == "float":
                    pois.append(zll_normfactor_name(flavour, bin_lo, bin_hi))

    return pois


def build_poi_items(args):
    """Build the ordered POI item list shared by Job and Fit blocks."""
    wps = args.working_points["wp"]

    if args.noSFc:
        flavours = ("b", "l")
    else:
        flavours = ("b", "l", "c")
    if args.fitLCali:
        flavours = ("l")

    pt_items = []
    for key, value in args.jet_pt.items():
        match = re.fullmatch(r"pt(\d+)", key)
        pt_items.append((int(match.group(1)), value[0], value[1]))

    pt_items.sort(key=lambda item: item[0])

    poi_items = []
    for wp_i in wps:
        for _, pt_low, pt_high in pt_items:
            for flav in flavours:
                wp_param = pcbt_wp_for_sf_param(args, flav, wp_i)
                poi_items.append(f"SF{flav}_pcbt{wp_param}_{pt_low}_{pt_high}")

    unitary_norm_mode = getattr(args, "use_unitary_norm_model", False)
    if unitary_norm_mode:
        poi_items = ["Norm.", "Norm_b", "Norm_c", "Norm_l"] + poi_items

    has_zll_norms = has_zll_normfactor_samples(args)
    ttbar_norm_pois = floating_ttbar_norm_pois(args)
    if ttbar_norm_pois:
        poi_items = ttbar_norm_pois + poi_items

    if (
        has_zll_norms
        and getattr(args, "per_flavor_norm_ptbins", False)
        and not unitary_norm_mode
    ):
        pt_pairs = pt_pairs_from_args(args)
        poi_items = floating_region_flavour_norm_pois(args) + poi_items

    if (
        has_zll_norms
        and getattr(args, "per_flavor_norm", False)
        and not unitary_norm_mode
        and not (
            getattr(args, "per_flavor_norm_wp", False)
            or getattr(args, "per_flavor_norm_ptbins", False)
        )
    ):
        pref = []
        if getattr(args, "merge_cl_norms", False):
            if should_float_flavour(args, "b"):
                pref.append(zll_normfactor_name("b"))
            if should_float_merged_cl(args):
                pref.append(zll_merged_cl_normfactor_name())
        else:
            if should_float_flavour(args, "b"):
                pref.append(zll_normfactor_name("b"))
            if should_float_flavour(args, "c"):
                pref.append(zll_normfactor_name("c"))
            if should_float_flavour(args, "l"):
                pref.append(zll_normfactor_name("l"))
        poi_items = pref + poi_items

    if (
        getattr(args, "float_flavour_norms", False)
        or getattr(args, "float_flavour_norms_list", [])
    ) and not unitary_norm_mode:
        norm_items = []
        if not (
            getattr(args, "per_flavor_norm", False)
            or getattr(args, "per_flavor_norm_wp", False)
            or getattr(args, "per_flavor_norm_ptbins", False)
        ):
            norm_items.append("Norm.")

        poi_items = norm_items + poi_items

    if getattr(args, "include_global_norm_poi", False):
        poi_items.insert(0, "Norm.")

    return dedupe_preserve_order(poi_items)


def normfactor_sample_tokens(samples: str):
    return [token.strip() for token in str(samples).split(",") if token.strip()]


def validate_normfactor_samples(name: str, samples: str) -> None:
    """Guardrail: generated NormFactors must never target data samples."""
    offenders = []
    for token in normfactor_sample_tokens(samples):
        base = token.split("*", 1)[0].strip()
        if base.startswith("data") or base.startswith("Zll_data"):
            offenders.append(token)
    if offenders:
        raise ValueError(
            f"NormFactor {name} must not target data samples: {', '.join(offenders)}"
        )


def normfactor_block(
    name: str,
    samples: str,
    floating: bool,
    nominal: float = 1.0,
    minimum: float = 0.3,
    maximum: float = 2.0,
    tau: Optional[float] = None,
    include_constant_when_floating: bool = False,
) -> dict:
    validate_normfactor_samples(name, samples)
    block = {
        "NormFactor": name,
        "Nominal": 1.0 if floating else nominal,
        "Min": minimum,
        "Max": maximum,
        "Samples": samples,
    }
    if tau is not None:
        block["Tau"] = float(tau)
    elif floating:
        if include_constant_when_floating:
            block["Constant"] = False
    else:
        block["Constant"] = True
    return block


def new_normfactor_block(
    name: str, samples: str, floating: bool, tau: Optional[float] = None
) -> dict:
    return normfactor_block(name, samples, floating=floating, tau=tau)


def zll_normfactor_block(
    name: str,
    samples: str,
    nominal: float,
    floating: bool,
    include_constant_when_floating: bool = False,
) -> dict:
    return normfactor_block(
        name,
        samples,
        floating=floating,
        nominal=nominal,
        include_constant_when_floating=include_constant_when_floating,
    )


def global_normfactor_block(
    name: str,
    samples: str,
    nominal: float,
    floating: bool,
    minimum: float = 0.0,
    maximum: float = 7.0,
) -> dict:
    """Build legacy/global NormFactor blocks while preserving their shape."""
    validate_normfactor_samples(name, samples)
    block = {
        "NormFactor": name,
        "Min": minimum,
        "Max": maximum,
        "Nominal": nominal,
        "Samples": samples,
    }
    if not floating:
        block["Constant"] = True
    return block


def expression_normfactor_block(name: str, expression: str, samples: str) -> dict:
    """Build expression-backed NormFactor blocks with the data-sample guard."""
    validate_normfactor_samples(name, samples)
    return {
        "NormFactor": name,
        "Expression": expression,
        "Samples": samples,
    }


def build_unitary_norm_factors(
    fb: float, fc: float, fl: float, *, include_global: bool
) -> list[dict]:
    """Build legacy unitary flavour NormFactors from resolved fractions."""
    blocks = []
    if include_global:
        blocks.append(global_normfactor_block("Norm.", "*", nominal=1.0, floating=True))
    blocks.append(global_normfactor_block("Norm_b", "*b_jets*", nominal=1.0, floating=True))
    blocks.append(global_normfactor_block("Norm_c", "*c_jets*", nominal=1.0, floating=True))
    norm_l_expr = (
        f"(1 - ({fb:.12g})*Norm_b - ({fc:.12g})*Norm_c)/({fl:.12g}):Norm_b,Norm_c"
    )
    blocks.append(expression_normfactor_block("Norm_l", norm_l_expr, "*light_jets*"))
    return blocks


def merged_cl_nominal(norm_c: float, norm_l: float, yield_c: float, yield_l: float) -> float:
    try:
        if (yield_c + yield_l) > 0:
            return (norm_c * yield_c + norm_l * yield_l) / (yield_c + yield_l)
        return (norm_c + norm_l) / 2.0
    except Exception:
        return (norm_c + norm_l) / 2.0


def build_zll_ptbin_norm_factors(args, total_yield_ratio, nominal_yield):
    norm_factors = []
    for bin_lo, bin_hi in pt_pairs_from_args(args):
        if getattr(args, "merge_cl_norms", False):
            norm_val_b = total_yield_ratio("b", bin_lo, bin_hi)
            norm_factors.append(
                zll_normfactor_block(
                    zll_normfactor_name("b", bin_lo, bin_hi),
                    samples_for_zll_normfactor("b", bin_lo, bin_hi),
                    norm_val_b,
                    should_float_flavour(args, "b"),
                    include_constant_when_floating=True,
                )
            )

            norm_val_c = total_yield_ratio("c", bin_lo, bin_hi)
            norm_val_l = total_yield_ratio("l", bin_lo, bin_hi)
            yield_c = nominal_yield("c", bin_lo, bin_hi, wp=None)
            yield_l = nominal_yield("l", bin_lo, bin_hi, wp=None)
            norm_factors.append(
                zll_normfactor_block(
                    zll_merged_cl_normfactor_name(bin_lo, bin_hi),
                    (
                        f"{samples_for_zll_normfactor('c', bin_lo, bin_hi)}, "
                        f"{samples_for_light_normfactor(args, bin_lo, bin_hi)}"
                    ),
                    merged_cl_nominal(norm_val_c, norm_val_l, yield_c, yield_l),
                    should_float_merged_cl(args),
                    include_constant_when_floating=True,
                )
            )
            continue

        for flavour in CANONICAL_FLAVOURS:
            policies = getattr(args, "parameter_policies", {}) or {}
            policy = policies.get(f"Norm_Zll_{flavour}", "off")
            if policy == "off":
                continue
            norm_val, floating = norm_nominal_from_policy(
                args,
                policy,
                lambda flavour=flavour, bin_lo=bin_lo, bin_hi=bin_hi: total_yield_ratio(
                    flavour, bin_lo, bin_hi
                ),
            )
            samples = (
                samples_for_light_normfactor(args, bin_lo, bin_hi)
                if flavour == "l"
                else samples_for_zll_normfactor(flavour, bin_lo, bin_hi)
            )
            norm_factors.append(
                zll_normfactor_block(
                    zll_normfactor_name(flavour, bin_lo, bin_hi),
                    samples,
                    norm_val,
                    floating,
                )
            )
    return norm_factors


def build_zll_global_norm_factors(args, total_yield_ratio):
    pt_pairs = pt_pairs_from_args(args)
    bin_lo, bin_hi = pt_pairs[0][0], pt_pairs[-1][1]
    norm_factors = []

    if getattr(args, "merge_cl_norms", False):
        norm_val_b = total_yield_ratio("b", bin_lo, bin_hi)
        norm_val_c = total_yield_ratio("c", bin_lo, bin_hi)
        norm_val_l = total_yield_ratio("l", bin_lo, bin_hi)
        merged_nominal = (norm_val_c + norm_val_l) / 2.0

        norm_b = zll_normfactor_block(
            zll_normfactor_name("b"),
            samples_for_zll_normfactor("b"),
            norm_val_b,
            should_float_flavour(args, "b"),
            include_constant_when_floating=True,
        )
        norm_cl = zll_normfactor_block(
            zll_merged_cl_normfactor_name(),
            f"{samples_for_zll_normfactor('c')}, {samples_for_zll_normfactor('l')}",
            merged_nominal,
            should_float_merged_cl(args),
            include_constant_when_floating=True,
        )
        norm_factors.extend([norm_b, norm_cl])
        return norm_factors

    for flavour in CANONICAL_FLAVOURS:
        policies = getattr(args, "parameter_policies", {}) or {}
        policy = policies.get(f"Norm_Zll_{flavour}", "off")
        if policy == "off":
            continue
        norm_val, floating = norm_nominal_from_policy(
            args,
            policy,
            lambda flavour=flavour: total_yield_ratio(flavour, bin_lo, bin_hi),
        )

        norm_factors.append(
            zll_normfactor_block(
                zll_normfactor_name(flavour),
                samples_for_zll_normfactor(flavour),
                norm_val,
                floating,
            )
        )

    return norm_factors


def build_w_probe_norm_factors(args):
    if not (
        getattr(args, "use_ttbar_sl_norm_factors", False)
        and getattr(args, "use_w_probe_norm_factors", False)
    ):
        return []

    norm_factors = []
    for pt1, pt2 in w_probe_pt_combinations(args):
        pt_name = f"{pt_label(pt1[0], pt1[1])}_{pt_label(pt2[0], pt2[1])}"
        for combo in W_PROBE_FLAVOUR_COMBOS:
            short_name = f"Norm_W_{combo}"
            full_name = f"{short_name}_{pt_name}"
            nominal, floating, tau = ttbar_norm_block_state(
                args, "Norm_W", short_name, full_name
            )
            norm_factors.append(
                normfactor_block(
                    full_name,
                    samples_for_w_probe_normfactor(combo, pt1, pt2),
                    floating,
                    nominal=nominal,
                    tau=tau,
                )
            )
    return norm_factors


def build_blep_norm_factors(args):
    if not (
        getattr(args, "use_ttbar_sl_norm_factors", False)
        and getattr(args, "use_blep_norm_factors", False)
    ):
        return []

    norm_factors = []
    constrain_charm = getattr(args, "constrain_benhanced_charm_norms", False)
    charm_tau = getattr(args, "benhanced_charm_norm_tau", 0.05)
    for bin_lo, bin_hi in pt_pairs_from_args(args):
        pt_name = pt_label(bin_lo, bin_hi)
        for flavour in CANONICAL_FLAVOURS:
            short_name = f"Norm_bLep_{flavour}"
            full_name = f"{short_name}_{pt_name}"
            nominal, floating, tau = ttbar_norm_block_state(
                args, "Norm_bLep", short_name, full_name
            )
            if (
                tau is None
                and constrain_charm
                and flavour == "c"
                and short_name not in parameter_overrides(args)
            ):
                tau = charm_tau
                floating = True
            norm_factors.append(
                normfactor_block(
                    full_name,
                    samples_for_blep_normfactor(
                        flavour,
                        bin_lo,
                        bin_hi,
                        include_split=bool(
                            getattr(args, "enable_electron_mlb_splits", False)
                            or getattr(args, "enable_electron_mult3_splits", False)
                        ),
                    ),
                    floating,
                    nominal=nominal,
                    tau=tau,
                )
            )
    return norm_factors


def build_ttbar_sl_norm_factors(args):
    return build_w_probe_norm_factors(args) + build_blep_norm_factors(args)
