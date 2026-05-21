"""AntiSF coefficient and expression policy for PCBT config generation."""

from __future__ import annotations

from dataclasses import dataclass
import re

import config_tools.effmc_utils as effmc_utils
from config_tools.parameter_policy import dedupe_preserve_order, pcbt_wp_for_sf_param


@dataclass(frozen=True)
class AntiSFCoefficients:
    pass_coefficients: dict[str, float]
    fail_efficiency: float
    denominator: float
    pass_yields: dict[str, float] | None = None
    fail_yield: float | None = None
    fail_source_wp: str = "100"


def default_yield_reader(flavour, args, wp, bin_lo, bin_hi):
    return effmc_utils.get_mc_pass_fail_yields_pt_sim_allmc(
        flavour, args, wp, bin_lo, bin_hi
    )


def antisf_coefficients(
    args,
    wps,
    jet_flavour,
    bin_lo,
    bin_hi,
    yield_reader=default_yield_reader,
) -> AntiSFCoefficients:
    """Return pass coefficients and fail efficiency for AntiSF.

    The AntiSF expression is:

    AntiSF = (1 - sum(SF_i * tagged_eff_i)) / fail_eff
    """
    pass_yields = {}
    fail_wp = "100"

    for wp in wps:
        wp_str = str(wp)
        n_pass_i, _ = yield_reader(jet_flavour, args, wp_str, bin_lo, bin_hi)
        pass_yields[wp_str] = float(n_pass_i)

    n_fail, _ = yield_reader(jet_flavour, args, fail_wp, bin_lo, bin_hi)
    n_fail = float(n_fail)
    denominator = sum(float(v) for v in pass_yields.values()) + n_fail
    if denominator > 0.0:
        fail_eff = n_fail / denominator
        pass_coeffs = {wp: float(value) / denominator for wp, value in pass_yields.items()}
    else:
        print(
            f"WARNING: zero denominator while building AntiSF coeffs for "
            f"flav={jet_flavour} pT=[{bin_lo},{bin_hi}]; using tiny fail fraction"
        )
        fail_eff = 1e-6
        pass_coeffs = {str(wp): 0.0 for wp in wps}

    if fail_eff <= 0:
        print(
            f"WARNING: anti_eff <= 0 for flav={jet_flavour} pT=[{bin_lo},{bin_hi}] "
            f"(anti_eff={fail_eff}); using 1e-6"
        )
        fail_eff = 1e-6

    coefficients = AntiSFCoefficients(
        pass_coeffs,
        fail_eff,
        denominator,
        pass_yields=dict(pass_yields),
        fail_yield=n_fail,
        fail_source_wp=fail_wp,
    )
    if getattr(args, "debug_antisf", False):
        closure = sum(coefficients.pass_coefficients.values()) + coefficients.fail_efficiency
        print(
            "AntiSF debug "
            f"flav={jet_flavour} pT=[{bin_lo},{bin_hi}] "
            f"pass_yields={pass_yields} "
            f"fail_histogram=passPCBTWP{fail_wp} "
            f"fail_yield={n_fail:.6f} "
            f"denominator={denominator:.6f} "
            f"coefficients={pass_coeffs} "
            f"fail_eff={fail_eff:.6f} "
            f"closure_sum={closure:.12f}"
        )
    return coefficients


def validate_antisf_closure(coefficients: AntiSFCoefficients, tolerance=1e-9) -> bool:
    total = sum(coefficients.pass_coefficients.values()) + coefficients.fail_efficiency
    return abs(total - 1.0) <= tolerance


def expression_variables(args, wps, jet_flavour, bin_lo, bin_hi):
    items = []
    for wp in wps:
        wp_param = pcbt_wp_for_sf_param(args, jet_flavour, str(wp))
        items.append(f"SF{jet_flavour}_pcbt{wp_param}_{bin_lo}_{bin_hi}")
    return dedupe_preserve_order(items)


def build_antisf_expression(
    args,
    wps,
    jet_flavour,
    bin_lo,
    bin_hi,
    option=1,
    yield_reader=default_yield_reader,
) -> str:
    coefficients = antisf_coefficients(
        args, wps, jet_flavour, bin_lo, bin_hi, yield_reader=yield_reader
    )
    expression = "(1"
    for wp in wps:
        wp_str = str(wp)
        wp_param = pcbt_wp_for_sf_param(args, jet_flavour, wp_str)
        coeff = float(coefficients.pass_coefficients.get(wp_str, 0.0))
        expression += f"-(SF{jet_flavour}_pcbt{wp_param}_{bin_lo}_{bin_hi}*{coeff:.6f})"

    expression += f")/({coefficients.fail_efficiency:.6f})"
    if option == 2:
        expression = f"({expression})*({expression})"

    variables = expression_variables(args, wps, jet_flavour, bin_lo, bin_hi)
    return f"{expression}:{','.join(variables)}"


def parse_antisf_expression(expression: str):
    coeffs = {
        name: float(value)
        for name, value in re.findall(r"\((SF[bcsl]_pcbt[^*()]+)\*([0-9.eE+-]+)\)", expression)
    }
    denom_match = re.search(r"\)/\(([0-9.eE+-]+)\)", expression)
    denominator = float(denom_match.group(1)) if denom_match else None
    variables = []
    if ":" in expression:
        variables = [item.strip() for item in expression.rsplit(":", 1)[1].split(",") if item.strip()]
    return {
        "coefficients": coeffs,
        "denominator": denominator,
        "variables": variables,
    }
