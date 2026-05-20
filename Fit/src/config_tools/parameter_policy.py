import itertools
import re
from typing import Optional

from . import normfactor_policy
from .histonames import (
    CANONICAL_FLAVOURS,
    W_PROBE_FLAVOUR_COMBOS,
    check_flavour,
    dedupe_preserve_order,
    pt_label,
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


def sf_reference_source(args, flavour: str):
    flavour = check_flavour(flavour)
    policies = getattr(args, "parameter_policies", {}) or {}
    policy = str(policies.get(f"SF_{flavour}", "float")).strip().lower()
    if policy == "float":
        return None
    if policy == "fix":
        return "one"
    if policy == "fix_to_cdi":
        return "cdi"
    if policy == "fix_to_truth":
        return truth_reference_source_for_fit(args)
    if policy.startswith("fix_to_constant:"):
        return "constant"
    if policy.startswith("constrain:"):
        return "constrain"
    raise ValueError(f"Unsupported SF policy '{policy}' for SF_{flavour}")


def sf_parameter_update(args, flavour: str, cdi_value, truth_value) -> dict:
    source = sf_reference_source(args, flavour)
    if source is None:
        return {}
    if source == "one":
        nominal = 1.0
    elif source == "constant":
        policies = getattr(args, "parameter_policies", {}) or {}
        policy = policies.get(f"SF_{flavour}")
        nominal = norm_constant_value(policy)
    elif source == "cdi":
        nominal = cdi_value()
    elif source == "truth":
        nominal = truth_value()
    elif source == "constrain":
        policies = getattr(args, "parameter_policies", {}) or {}
        policy = policies.get(f"SF_{flavour}")
        return {"Tau": norm_constraint_tau(policy)}
    else:
        raise ValueError(f"Unsupported SF reference source '{source}'")
    return {"Nominal": float(f"{float(nominal):.6g}"), "Constant": "TRUE"}


def build_poi_items(args):
    """Build the ordered POI item list shared by Job and Fit blocks."""
    wps = args.working_points["wp"]
    policies = getattr(args, "parameter_policies", {}) or {}

    flavours = ("b", "l", "c")
    if getattr(args, "calibration_profile", "") == "zll":
        flavours = ("l")

    flavours = tuple(
        flav
        for flav in flavours
        if policies.get(f"SF_{flav}", "float") == "float"
        or str(policies.get(f"SF_{flav}", "float")).startswith("constrain:")
    )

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


def build_zll_ptbin_norm_factors(args, total_yield_ratio):
    norm_factors = []
    policies = getattr(args, "parameter_policies", {}) or {}
    for bin_lo, bin_hi in pt_pairs_from_args(args):
        for flavour in CANONICAL_FLAVOURS:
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
            norm_factors.append(
                zll_normfactor_block(
                    zll_normfactor_name(flavour, bin_lo, bin_hi),
                    samples_for_zll_normfactor(flavour, bin_lo, bin_hi),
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
            if combo in getattr(args, "exclude_w_probe_norms", []):
                continue
            short_name = f"Norm_W_{combo}"
            full_name = f"{short_name}_{pt_name}"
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
    for bin_lo, bin_hi in pt_pairs_from_args(args):
        pt_name = pt_label(bin_lo, bin_hi)
        for flavour in CANONICAL_FLAVOURS:
            short_name = f"Norm_bLep_{flavour}"
            full_name = f"{short_name}_{pt_name}"
            policy = ttbar_norm_policy(args, "Norm_bLep", short_name)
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
