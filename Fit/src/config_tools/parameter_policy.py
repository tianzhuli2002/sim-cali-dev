import itertools
import re
from typing import Optional

import config_tools.yield_io as yield_io
from . import normfactor_policy
from . import region_splits
from .histonames import (
    CANONICAL_FLAVOURS,
    ELECTRON_MLB_SPLIT_SUFFIXES,
    W_PROBE_FLAVOUR_COMBOS,
    blep_mlb_normfactor_name,
    check_flavour,
    dedupe_preserve_order,
    pt_label,
    samples_for_blep_mlb_normfactor,
    samples_for_blep_normfactor,
    samples_for_w_probe_normfactor,
    samples_for_zll_normfactor,
    zll_normfactor_name,
)

W_PROBE_OVERRIDE_GROUPS = {
    # Ordered, non-overlapping grouped controls for the native Norm_W_ij basis.
    # Light-containing categories are assigned to Norm_W_l first; remaining
    # charm-containing categories to Norm_W_c; bb is the pure-b remainder.
    "Norm_W_l": ("ll", "lc", "cl", "lb", "bl"),
    "Norm_W_c": ("cc", "cb", "bc"),
    "Norm_W_b": ("bb",),
}

POLICY_BASES = {
    "float",
    "fix_to_truth",
    "fix_to_cdi",
    "fix_to_constant",
    "constrain",
    "off",
}


def parse_parameter_policy(
    name: str,
    value: str,
    *,
    allow_off: bool,
    context: str = "parameters",
) -> str:
    """Validate and normalize one canonical parameter policy string."""
    policy = str(value).strip()
    prefix = f"{context}.{name}"

    if policy.startswith("fix_to_constant:"):
        raw = policy.split(":", 1)[1].strip()
        if not raw:
            raise ValueError(
                f"{prefix}=fix_to_constant requires an explicit value, "
                "for example fix_to_constant:1.0"
            )
        try:
            float(raw)
        except ValueError as exc:
            raise ValueError(
                f"{prefix}={policy} has invalid constant value; "
                "use fix_to_constant:<number>, for example fix_to_constant:1.0"
            ) from exc
        return policy

    if policy == "fix_to_constant":
        raise ValueError(
            f"{prefix}=fix_to_constant requires an explicit value, "
            "for example fix_to_constant:1.0"
        )

    if policy.startswith("constrain:"):
        raw = policy.split(":", 1)[1].strip()
        if not raw:
            raise ValueError(
                f"{prefix}=constrain requires an explicit tau, "
                "for example constrain:5"
            )
        try:
            tau = float(raw)
        except ValueError as exc:
            raise ValueError(
                f"{prefix}={policy} has invalid constrain value; "
                "use constrain:<number>, for example constrain:5"
            ) from exc
        if tau <= 0:
            raise ValueError(f"{prefix}={policy} requires constrain value > 0")
        return policy

    if policy == "constrain":
        raise ValueError(
            f"{prefix}=constrain requires an explicit tau, "
            "for example constrain:5"
        )

    allowed = {"float", "fix_to_truth", "fix_to_cdi"}
    if allow_off:
        allowed.add("off")
    if policy in allowed:
        return policy

    suffix = ", off" if allow_off else ""
    raise ValueError(
        f"{prefix} must be float, fix_to_truth, fix_to_cdi{suffix}, "
        "fix_to_constant:<value>, or constrain:<tau>"
    )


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
        getattr(args, "merge_SFl_65_70_PCBT", False)
        and jet_flavour == "l"
        and wp in ("70", "65")
    ):
        return "70"
    return wp


def fit_target(args) -> str:
    fit_model = getattr(args, "fit_model", None)
    if fit_model is not None:
        return getattr(fit_model, "fit_target", "data")
    return getattr(args, "fit_target", "data")


def truth_reference_source_for_fit(args) -> str:
    """Resolve legacy "truth" requests to the reference available for this fit.

    In alt-MC closure, truth means generator truth ratios. In data/asimov fits,
    there is no generator truth target, so truth-like fixed SFs use the CDI
    reference instead.
    """
    return "truth" if fit_target(args) == "alt_mc" else "cdi"


def norm_reference_source(args, policy: str) -> str:
    """Resolve a fixed NormFactor policy to the source available for this fit."""
    policy = parse_parameter_policy(
        "NormFactor", policy, allow_off=True, context="internal"
    )
    if policy == "fix_to_truth":
        return truth_reference_source_for_fit(args)
    if policy == "fix_to_cdi":
        return "cdi"
    if policy.startswith("fix_to_constant:"):
        return "constant"
    if policy.startswith("constrain:"):
        return "constrain"
    if policy in {"float", "off"}:
        return policy
    raise ValueError(f"Unsupported NormFactor policy '{policy}'")


def norm_constant_value(policy: str) -> float:
    """Return the explicit value from fix_to_constant:<value>."""
    policy = parse_parameter_policy(
        "parameter", policy, allow_off=True, context="internal"
    )
    _, _, raw_value = policy.partition(":")
    return float(raw_value)


def norm_nominal_from_policy(args, policy: str, truth_value) -> tuple[float, bool]:
    """Return (nominal, floating) for a region-owned NormFactor policy."""
    source = norm_reference_source(args, policy)
    if source == "float":
        return 1.0, True
    if source == "constrain":
        return 1.0, True
    if source == "truth":
        return float(truth_value()), False
    if source == "cdi":
        return 1.0, False
    if source == "constant":
        return norm_constant_value(policy), False
    if source == "off":
        return 1.0, False
    raise ValueError(f"Unsupported resolved NormFactor source '{source}'")


def norm_constraint_tau(policy: str) -> float:
    policy = parse_parameter_policy(
        "parameter", policy, allow_off=True, context="internal"
    )
    _, _, raw_value = policy.partition(":")
    tau = float(raw_value)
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


def normfactor_policy_for_name(args, family: str, short_name: str, full_name: str) -> str:
    """Resolve NormFactor policy using full-name, short-name, family precedence."""
    overrides = parameter_overrides(args)
    if full_name in overrides:
        return overrides[full_name]
    if short_name in overrides:
        return overrides[short_name]
    policies = getattr(args, "parameter_policies", {}) or {}
    if short_name in policies:
        return policies[short_name]
    if family in policies:
        return policies[family]
    if family == "Norm_W":
        return "float" if getattr(args, "float_w_probe_norm_factors", False) else "fix_to_cdi"
    if family == "Norm_bLep":
        return "float" if getattr(args, "float_blep_norm_factors", False) else "fix_to_cdi"
    return "float"


def ttbar_norm_policy(args, family: str, short_name: str) -> str:
    return normfactor_policy_for_name(args, family, short_name, short_name)


def ttbar_norm_truth_value(args, full_name: str) -> float:
    callback = getattr(args, "ttbar_norm_truth_value", None)
    if callback is None:
        raise RuntimeError(
            f"Missing ttbar truth-yield resolver for NormFactor '{full_name}'"
        )
    value = float(callback(full_name))
    if not math.isfinite(value):
        raise RuntimeError(
            f"Non-finite ttbar truth value for NormFactor '{full_name}': {value}"
        )
    return value


def ttbar_norm_block_state(args, family: str, short_name: str, full_name: str) -> tuple[float, bool, Optional[float]]:
    policy = normfactor_policy_for_name(args, family, short_name, full_name)
    source = norm_reference_source(args, policy)
    if source == "float":
        return 1.0, True, None
    if source == "constrain":
        return 1.0, True, norm_constraint_tau(policy)
    if source == "truth":
        return ttbar_norm_truth_value(args, full_name), False, None
    if source == "cdi":
        return 1.0, False, None
    if source == "constant":
        return norm_constant_value(policy), False, None
    if source == "off":
        return 1.0, False, None
    raise ValueError(f"Unsupported ttbar NormFactor source '{source}'")


def sf_parameter_name(args, flavour: str, wp: str, bin_lo: int, bin_hi: int) -> str:
    flavour = check_flavour(flavour)
    wp_param = pcbt_wp_for_sf_param(args, flavour, str(wp))
    return f"SF{flavour}_pcbt{wp_param}_{int(bin_lo)}_{int(bin_hi)}"


def sf_policy_for_name(args, flavour: str, wp=None, bin_lo=None, bin_hi=None) -> str:
    """Resolve SF policy using exact-bin, WP-level, family precedence."""
    flavour = check_flavour(flavour)
    overrides = getattr(args, "sf_parameter_overrides", {}) or {}
    if wp is not None:
        wp_param = pcbt_wp_for_sf_param(args, flavour, str(wp))
        if bin_lo is not None and bin_hi is not None:
            exact_name = f"SF{flavour}_pcbt{wp_param}_{int(bin_lo)}_{int(bin_hi)}"
            if exact_name in overrides:
                return overrides[exact_name]
        wp_name = f"SF{flavour}_pcbt{wp_param}"
        if wp_name in overrides:
            return overrides[wp_name]
    policies = getattr(args, "parameter_policies", {}) or {}
    return str(policies.get(f"SF_{flavour}", "float")).strip().lower()


def sf_reference_source(args, flavour: str, wp=None, bin_lo=None, bin_hi=None):
    flavour = check_flavour(flavour)
    policy = sf_policy_for_name(args, flavour, wp, bin_lo, bin_hi)
    if policy == "float":
        return None
    if policy == "fix_to_cdi":
        return "cdi"
    if policy == "fix_to_truth":
        return truth_reference_source_for_fit(args)
    if policy.startswith("fix_to_constant:"):
        return "constant"
    if policy.startswith("constrain:"):
        return "constrain"
    raise ValueError(f"Unsupported SF policy '{policy}' for SF_{flavour}")


def sf_parameter_update(args, flavour: str, cdi_value, truth_value, wp=None, bin_lo=None, bin_hi=None) -> dict:
    source = sf_reference_source(args, flavour, wp, bin_lo, bin_hi)
    if source is None:
        return {}
    if source == "constant":
        policy = sf_policy_for_name(args, flavour, wp, bin_lo, bin_hi)
        nominal = norm_constant_value(policy)
    elif source == "cdi":
        nominal = cdi_value()
    elif source == "truth":
        nominal = truth_value()
    elif source == "constrain":
        policy = sf_policy_for_name(args, flavour, wp, bin_lo, bin_hi)
        return {"Tau": norm_constraint_tau(policy)}
    else:
        raise ValueError(f"Unsupported SF reference source '{source}'")
    return {"Nominal": float(f"{float(nominal):.6g}"), "Constant": "TRUE"}


def build_poi_items(args):
    """Build the ordered POI item list shared by Job and Fit blocks."""
    wps = args.working_points["wp"]
    flavours = ("b", "l", "c")
    if getattr(args, "calibration_profile", "") == "zll":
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
                policy = sf_policy_for_name(args, flav, wp_i, pt_low, pt_high)
                if policy == "float" or policy.startswith("constrain:"):
                    wp_param = pcbt_wp_for_sf_param(args, flav, wp_i)
                    poi_items.append(f"SF{flav}_pcbt{wp_param}_{pt_low}_{pt_high}")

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
    if not floating:
        minimum = min(float(minimum), float(nominal))
        maximum = max(float(maximum), float(nominal))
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


def zll_normfactor_block(
    name: str,
    samples: str,
    nominal: float,
    floating: bool,
    tau: Optional[float] = None,
    include_constant_when_floating: bool = False,
) -> dict:
    return normfactor_block(
        name,
        samples,
        floating=floating,
        nominal=nominal,
        tau=tau,
        include_constant_when_floating=include_constant_when_floating,
    )


def zll_flavfrac_scale_name(flavour: str, bin_lo: int, bin_hi: int) -> str:
    return f"ZllFlavFracScale_{check_flavour(flavour)}_{pt_label(bin_lo, bin_hi)}"


def zll_yield_parameter_name(bin_lo: int, bin_hi: int) -> str:
    return f"Norm_Zll_yield_{pt_label(bin_lo, bin_hi)}"


def zll_frac_b_parameter_name(bin_lo: int, bin_hi: int) -> str:
    return f"Frac_Zll_b_{pt_label(bin_lo, bin_hi)}"


def zll_frac_c_cond_parameter_name(bin_lo: int, bin_hi: int) -> str:
    return f"Frac_Zll_c_given_notb_{pt_label(bin_lo, bin_hi)}"


def _fmt_float(value: float) -> str:
    return f"{float(value):.10g}"


def _zll_flavfrac_expression(flavour: str, bin_lo: int, bin_hi: int, fractions: dict[str, float]) -> str:
    yield_param = zll_yield_parameter_name(bin_lo, bin_hi)
    frac_b = zll_frac_b_parameter_name(bin_lo, bin_hi)
    frac_c_cond = zll_frac_c_cond_parameter_name(bin_lo, bin_hi)
    b_initial = fractions["b"]
    c_initial = fractions["c"]
    l_initial = fractions["l"]
    c_cond_initial = c_initial / (c_initial + l_initial)

    yield_spec = f"{yield_param}[1,0.3,3.0]"
    frac_b_spec = f"{frac_b}[{_fmt_float(b_initial)},0,1]"
    frac_c_spec = f"{frac_c_cond}[{_fmt_float(c_cond_initial)},0,1]"

    if flavour == "b":
        formula = f"{yield_param}*{frac_b}/{_fmt_float(b_initial)}"
    elif flavour == "c":
        formula = (
            f"{yield_param}*(1-{frac_b})*{frac_c_cond}/"
            f"{_fmt_float(c_initial)}"
        )
    elif flavour == "l":
        formula = (
            f"{yield_param}*(1-{frac_b})*(1-{frac_c_cond})/"
            f"{_fmt_float(l_initial)}"
        )
    else:
        raise ValueError(f"Unsupported Zll flavour '{flavour}'")

    # TRExFitter supports expression-introduced parameters via
    # Expression: formula:param[initial,min,max],...
    return f"{formula}:{yield_spec},{frac_b_spec},{frac_c_spec}"


def _zll_flavfrac_summary_entry(args, bin_lo: int, bin_hi: int, yields: dict[str, float], tokens: dict[str, list[str]]):
    total = sum(yields[flavour] for flavour in CANONICAL_FLAVOURS)
    if total <= 0.0:
        raise ValueError(
            f"zll_flav_frac cannot initialise pT bin {bin_lo}_{bin_hi}: "
            "total nominal Zll MC yield is zero."
        )

    fractions = {flavour: yields[flavour] / total for flavour in CANONICAL_FLAVOURS}
    zero_flavours = [
        flavour for flavour in CANONICAL_FLAVOURS if fractions[flavour] <= 0.0
    ]
    if zero_flavours:
        raise ValueError(
            f"zll_flav_frac cannot initialise pT bin {bin_lo}_{bin_hi}: "
            "zero nominal fraction for flavour(s) "
            + ", ".join(zero_flavours)
            + ". The scale denominator would be zero."
        )
    if fractions["c"] + fractions["l"] <= 0.0:
        raise ValueError(
            f"zll_flav_frac cannot initialise pT bin {bin_lo}_{bin_hi}: "
            "non-b nominal fraction is zero."
        )

    c_cond_initial = fractions["c"] / (fractions["c"] + fractions["l"])
    scale_expressions = {
        flavour: _zll_flavfrac_expression(flavour, bin_lo, bin_hi, fractions).split(":", 1)[0]
        for flavour in CANONICAL_FLAVOURS
    }

    entry = {
        "pt_bin": pt_label(bin_lo, bin_hi),
        "total_yield": total,
        "yields": dict(yields),
        "fractions": fractions,
        "parameters": {
            "yield": zll_yield_parameter_name(bin_lo, bin_hi),
            "independent_fractions": [
                zll_frac_b_parameter_name(bin_lo, bin_hi),
                zll_frac_c_cond_parameter_name(bin_lo, bin_hi),
            ],
            "derived_fractions": {
                f"Frac_Zll_c_{pt_label(bin_lo, bin_hi)}": (
                    f"(1-{zll_frac_b_parameter_name(bin_lo, bin_hi)})"
                    f"*{zll_frac_c_cond_parameter_name(bin_lo, bin_hi)}"
                ),
                f"Frac_Zll_l_{pt_label(bin_lo, bin_hi)}": (
                    f"(1-{zll_frac_b_parameter_name(bin_lo, bin_hi)})"
                    f"*(1-{zll_frac_c_cond_parameter_name(bin_lo, bin_hi)})"
                ),
            },
            "conditional_c_initial": c_cond_initial,
        },
        "scale_expressions": scale_expressions,
        "source_samples": tokens,
    }
    return fractions, entry


def build_zll_flavfrac_norm_factors(args):
    norm_factors = []
    summary = {
        "model": "zll_flav_frac",
        "unity_constraint": (
            "Frac_Zll_b is independent; Frac_Zll_c = "
            "(1-Frac_Zll_b)*Frac_Zll_c_given_notb; Frac_Zll_l = "
            "(1-Frac_Zll_b)*(1-Frac_Zll_c_given_notb)."
        ),
        "pt_bins": [],
    }
    print("INFO: zll_flav_frac enabled.")

    for bin_lo, bin_hi in pt_pairs_from_args(args):
        yields, tokens = yield_io.zll_nominal_flavour_yields(
            args,
            bin_lo,
            bin_hi,
            sample_blocks=getattr(args, "_generated_sample_blocks", None),
        )
        fractions, entry = _zll_flavfrac_summary_entry(args, bin_lo, bin_hi, yields, tokens)
        summary["pt_bins"].append(entry)
        print(
            "INFO: zll_flav_frac pT bin {}: initial fractions b={:.6g}, c={:.6g}, l={:.6g}; "
            "parameters {}, {}, {}".format(
                pt_label(bin_lo, bin_hi),
                fractions["b"],
                fractions["c"],
                fractions["l"],
                zll_yield_parameter_name(bin_lo, bin_hi),
                zll_frac_b_parameter_name(bin_lo, bin_hi),
                zll_frac_c_cond_parameter_name(bin_lo, bin_hi),
            )
        )

        for flavour in CANONICAL_FLAVOURS:
            norm_factors.append(
                {
                    "NormFactor": zll_flavfrac_scale_name(flavour, bin_lo, bin_hi),
                    "Nominal": 1,
                    "Min": 0,
                    "Max": 5,
                    "Expression": _zll_flavfrac_expression(flavour, bin_lo, bin_hi, fractions),
                    "Samples": samples_for_zll_normfactor(flavour, bin_lo, bin_hi),
                }
            )

    args._zll_flavfrac_summary = summary
    return norm_factors


def build_zll_ptbin_norm_factors(args, total_yield_ratio):
    if getattr(args, "zll_flav_frac", False):
        return build_zll_flavfrac_norm_factors(args)

    norm_factors = []
    policies = getattr(args, "parameter_policies", {}) or {}
    for bin_lo, bin_hi in pt_pairs_from_args(args):
        for flavour in CANONICAL_FLAVOURS:
            short_name = f"Norm_Zll_{flavour}"
            full_name = zll_normfactor_name(flavour, bin_lo, bin_hi)
            policy = normfactor_policy_for_name(args, "Norm_Zll", short_name, full_name)
            if policy == "off":
                continue
            norm_val, floating = norm_nominal_from_policy(
                args,
                policy,
                lambda flavour=flavour, bin_lo=bin_lo, bin_hi=bin_hi: total_yield_ratio(
                    flavour, bin_lo, bin_hi
                ),
            )
            tau = norm_constraint_tau(policy) if str(policy).startswith("constrain:") else None
            norm_factors.append(
                zll_normfactor_block(
                    full_name,
                    samples_for_zll_normfactor(flavour, bin_lo, bin_hi),
                    norm_val,
                    floating,
                    tau=tau,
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
    light_charm_combos = ("ll", "lc", "cl")
    for pt1, pt2 in w_probe_pt_combinations(args):
        pt_name = f"{pt_label(pt1[0], pt1[1])}_{pt_label(pt2[0], pt2[1])}"
        if getattr(args, "merge_wprobe_light_charm_norms", False):
            included_lcl = [
                combo
                for combo in light_charm_combos
                if combo not in getattr(args, "exclude_w_probe_norms", [])
                and (combo, pt_label(pt1[0], pt1[1]), pt_label(pt2[0], pt2[1]))
                not in getattr(args, "exclude_w_probe_norm_bins", set())
            ]
            if included_lcl:
                short_name = "Norm_W_lcl"
                full_name = f"{short_name}_{pt_name}"
                policy = normfactor_policy_for_name(args, "Norm_W", short_name, full_name)
                if policy != "off":
                    nominal, floating, tau = ttbar_norm_block_state(
                        args, "Norm_W", short_name, full_name
                    )
                    samples = ", ".join(
                        samples_for_w_probe_normfactor(combo, pt1, pt2, args)
                        for combo in included_lcl
                    )
                    norm_factors.append(
                        normfactor_block(
                            full_name,
                            samples,
                            floating,
                            nominal=nominal,
                            tau=tau,
                        )
                    )
        for combo in W_PROBE_FLAVOUR_COMBOS:
            if getattr(args, "merge_wprobe_light_charm_norms", False) and combo in light_charm_combos:
                continue
            if combo in getattr(args, "exclude_w_probe_norms", []):
                continue
            if (combo, pt_label(pt1[0], pt1[1]), pt_label(pt2[0], pt2[1])) in getattr(
                args, "exclude_w_probe_norm_bins", set()
            ):
                continue
            short_name = f"Norm_W_{combo}"
            full_name = f"{short_name}_{pt_name}"
            policy = normfactor_policy_for_name(args, "Norm_W", short_name, full_name)
            if policy == "off":
                continue
            nominal, floating, tau = ttbar_norm_block_state(
                args, "Norm_W", short_name, full_name
            )
            norm_factors.append(
                normfactor_block(
                    full_name,
                    samples_for_w_probe_normfactor(combo, pt1, pt2, args),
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
    mlb_flavours = tuple(getattr(args, "blep_mlb_flavours", []) or [])
    use_mlb_split_norms = bool(mlb_flavours)
    mlb_suffixes = []
    if use_mlb_split_norms:
        if not getattr(args, "enable_electron_mlb_splits", False):
            raise ValueError(
                "norm_factors.blep_mlb_flavours requires region_splits.electron_mlb"
            )
        mlb_mode = getattr(args, "electron_mlb_split_mode", "none")
        mlb_suffixes = list(ELECTRON_MLB_SPLIT_SUFFIXES.get(mlb_mode, ()))
        if not mlb_suffixes:
            raise ValueError("bLep mLB NormFactors require electron_mlb = four_bin")

    for bin_lo, bin_hi in pt_pairs_from_args(args):
        pt_name = pt_label(bin_lo, bin_hi)
        for flavour in CANONICAL_FLAVOURS:
            short_name = f"Norm_bLep_{flavour}"
            full_name = f"{short_name}_{pt_name}"
            policy = normfactor_policy_for_name(args, "Norm_bLep", short_name, full_name)
            nominal, floating, tau = ttbar_norm_block_state(
                args, "Norm_bLep", short_name, full_name
            )
            tau = normfactor_policy.charm_constraint_tau(
                args, flavour, policy, tau
            )
            if tau is not None:
                floating = True
            norm_factors.append(
                normfactor_block(
                    full_name,
                    samples_for_blep_normfactor(
                        flavour,
                        bin_lo,
                        bin_hi,
                        include_fail=not region_splits.electron_fail_parent_replaced(args),
                        include_split=bool(
                            region_splits.active_electron_fail_split(args)
                        )
                        and flavour not in mlb_flavours,
                    ),
                    floating,
                    nominal=nominal,
                    tau=tau,
                )
            )
            if flavour not in mlb_flavours:
                continue
            for mlb_suffix in mlb_suffixes:
                split_full_name = blep_mlb_normfactor_name(
                    flavour, bin_lo, bin_hi, mlb_suffix
                )
                split_nominal, split_floating, split_tau = ttbar_norm_block_state(
                    args, "Norm_bLep", short_name, split_full_name
                )
                norm_factors.append(
                    normfactor_block(
                        split_full_name,
                        samples_for_blep_mlb_normfactor(
                            flavour, bin_lo, bin_hi, mlb_suffix
                        ),
                        split_floating,
                        nominal=split_nominal,
                    )
                )
    return norm_factors


def build_ttbar_sl_norm_factors(args):
    return build_w_probe_norm_factors(args) + build_blep_norm_factors(args)
