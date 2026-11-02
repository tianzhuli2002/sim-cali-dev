"""AntiSF coefficient and expression policy for PCBT config generation."""

from __future__ import annotations

from dataclasses import dataclass
from collections.abc import Mapping
import inspect
import math
import re

import config_tools.effmc_utils as effmc_utils
from config_tools.parameter_policy import (
    dedupe_preserve_order,
    pcbt_wp_for_sf_param,
    sf_parameter_name,
)


@dataclass(frozen=True)
class AntiSFCoefficients:
    pass_coefficients: dict[str, float]
    fail_efficiency: float
    denominator: float
    pass_yields: dict[str, float] | None = None
    fail_yield: float | None = None
    fail_source_wp: str = "100"
    sf_parameter_names: dict[str, str] | None = None


def default_yield_reader(flavour, args, wp, bin_lo, bin_hi, sample_blocks=None):
    from config_tools.fit_yield_contract import physical_reference_sample_blocks

    sample_blocks = physical_reference_sample_blocks(args, sample_blocks)
    return effmc_utils.get_mc_pass_fail_yields_pt_sim_allmc(
        flavour, args, wp, bin_lo, bin_hi, sample_blocks=sample_blocks
    )


def _read_yield(yield_reader, flavour, args, wp, bin_lo, bin_hi, sample_blocks):
    if sample_blocks is not None and "sample_blocks" in inspect.signature(
        yield_reader
    ).parameters:
        return yield_reader(
            flavour, args, wp, bin_lo, bin_hi, sample_blocks=sample_blocks
        )
    return yield_reader(flavour, args, wp, bin_lo, bin_hi)


def antisf_coefficients(
    args,
    wps,
    jet_flavour,
    bin_lo,
    bin_hi,
    yield_reader=default_yield_reader,
    sample_blocks=None,
) -> AntiSFCoefficients:
    """Return pass coefficients and fail efficiency for AntiSF.

    The AntiSF expression is:

    AntiSF = (1 - sum(SF_i * tagged_eff_i)) / fail_eff
    """
    pass_yields = {}
    fail_wp = "100"

    for wp in wps:
        wp_str = str(wp)
        n_pass_i, _ = _read_yield(
            yield_reader, jet_flavour, args, wp_str, bin_lo, bin_hi, sample_blocks
        )
        pass_yields[wp_str] = float(n_pass_i)

    n_fail, _ = _read_yield(
        yield_reader, jet_flavour, args, fail_wp, bin_lo, bin_hi, sample_blocks
    )
    n_fail = float(n_fail)
    all_yields = [*pass_yields.values(), n_fail]
    if not all(math.isfinite(float(value)) for value in all_yields):
        raise RuntimeError(
            f"Non-finite AntiSF yields for flavour={jet_flavour}, "
            f"pT=[{bin_lo},{bin_hi}]: pass={pass_yields}, fail={n_fail}"
        )

    if any(value < 0.0 for value in pass_yields.values()):
        raise RuntimeError(
            f"Negative exclusive AntiSF probability for flavour={jet_flavour}, "
            f"pT=[{bin_lo},{bin_hi}): pass={pass_yields}, fail={n_fail}"
        )
    denominator = sum(float(value) for value in pass_yields.values()) + n_fail
    if denominator <= 0.0:
        raise RuntimeError(
            f"Non-positive AntiSF denominator for flavour={jet_flavour}, "
            f"pT=[{bin_lo},{bin_hi}]: pass={pass_yields}, fail={n_fail}"
        )

    fail_eff = n_fail / denominator
    if fail_eff <= 0.0:
        raise RuntimeError(
            f"Non-positive 100-90 fail efficiency for flavour={jet_flavour}, "
            f"pT=[{bin_lo},{bin_hi}]: fail={n_fail}, denominator={denominator}"
        )

    pass_coeffs = {
        wp: float(value) / denominator
        for wp, value in pass_yields.items()
    }

    coefficients = AntiSFCoefficients(
        pass_coeffs,
        fail_eff,
        denominator,
        pass_yields=dict(pass_yields),
        fail_yield=n_fail,
        fail_source_wp=fail_wp,
        sf_parameter_names={
            wp: sf_parameter_name(
                args,
                jet_flavour,
                pcbt_wp_for_sf_param(args, jet_flavour, wp),
                bin_lo,
                bin_hi,
            )
            for wp in pass_yields
        },
    )
    if not validate_antisf_closure(coefficients):
        raise RuntimeError(
            f"AntiSF efficiencies do not close for flavour={jet_flavour}, "
            f"pT=[{bin_lo},{bin_hi}): pass={pass_coeffs}, fail={fail_eff}"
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



def evaluate_antisf(
    coefficients: AntiSFCoefficients,
    sf_values: dict[str, float],
    sf_errors: dict[str, float] | None = None,
    *,
    sf_covariance=None,
) -> tuple[float, float]:
    """Evaluate AntiSF with a full SF covariance when one is supplied.

    ``sf_errors`` is retained as an explicitly diagonal fallback for callers
    that do not have the fitted covariance matrix.
    """

    required = set(coefficients.pass_coefficients)
    missing_values = sorted(required - set(sf_values))
    missing_errors = sorted(required - set(sf_errors or ())) if sf_covariance is None else []
    if missing_values or missing_errors:
        raise RuntimeError(
            f"Missing AntiSF inputs: values={missing_values}, errors={missing_errors}"
        )

    numerator = 1.0
    gradients = []
    covariance_names = []
    for wp, coefficient in coefficients.pass_coefficients.items():
        sf = float(sf_values[wp])
        error = None if sf_covariance is not None else abs(float(sf_errors[wp]))
        if not math.isfinite(sf) or (
            error is not None and not math.isfinite(error)
        ):
            raise RuntimeError(
                f"Non-finite AntiSF input for WP={wp}: sf={sf}, error={error}"
            )
        numerator -= coefficient * sf
        gradients.append(-coefficient / coefficients.fail_efficiency)
        covariance_names.append(
            (coefficients.sf_parameter_names or {}).get(wp, wp)
        )

    value = numerator / coefficients.fail_efficiency
    if sf_covariance is None:
        variance = sum(
            (coefficient / coefficients.fail_efficiency * abs(float(sf_errors[wp]))) ** 2
            for wp, coefficient in coefficients.pass_coefficients.items()
        )
    else:
        try:
            import numpy as np
            names = [
                (coefficients.sf_parameter_names or {}).get(wp, wp)
                for wp in coefficients.pass_coefficients
            ]
            if isinstance(sf_covariance, Mapping):
                matrix = np.asarray(
                    [
                        [
                            sf_covariance.get((left, right), sf_covariance.get((right, left)))
                            for right in names
                        ]
                        for left in names
                    ],
                    dtype=float,
                )
                if not np.all(np.isfinite(matrix)):
                    raise ValueError(
                        f"missing or non-finite named covariance entries for {names}"
                    )
            elif hasattr(sf_covariance, "loc"):
                try:
                    matrix = np.asarray(sf_covariance.loc[names, names], dtype=float)
                except (KeyError, TypeError) as exc:
                    raise ValueError(
                        f"correlation/covariance matrix is missing parameters {names}"
                    ) from exc
            else:
                matrix = np.asarray(sf_covariance, dtype=float)
            if matrix.shape != (len(gradients), len(gradients)):
                raise ValueError(
                    f"expected {(len(gradients), len(gradients))}, got {matrix.shape}"
                )
            variance = float(np.asarray(gradients) @ matrix @ np.asarray(gradients))
        except (TypeError, ValueError) as exc:
            raise RuntimeError(
                f"Invalid AntiSF SF covariance for parameters {covariance_names}: {exc}"
            ) from exc
        if not math.isfinite(variance) or variance < -1e-12:
            raise RuntimeError(
                f"Invalid AntiSF covariance variance={variance} for parameters "
                f"{covariance_names}"
            )
        variance = max(0.0, variance)
    uncertainty = math.sqrt(variance)
    if not math.isfinite(value) or not math.isfinite(uncertainty):
        raise RuntimeError(
            f"Non-finite AntiSF result: value={value}, uncertainty={uncertainty}"
        )
    return value, uncertainty


def sf_covariance_from_correlation(
    coefficients: AntiSFCoefficients,
    sf_errors: Mapping[str, float],
    correlation_matrix,
) -> dict[tuple[str, str], float]:
    """Build a named SF covariance from the fitted correlation matrix.

    The parameter names stored in ``coefficients`` are the canonical Fit
    names, including pT and any tied-WP identity.  Fixed parameters may be
    absent from the fitted correlation matrix because their uncertainty is
    zero; their covariance entries are therefore explicitly zero.
    """
    names = [
        (coefficients.sf_parameter_names or {}).get(wp, wp)
        for wp in coefficients.pass_coefficients
    ]
    errors = [abs(float(sf_errors[wp])) for wp in coefficients.pass_coefficients]
    if not all(math.isfinite(error) for error in errors):
        raise RuntimeError(f"Non-finite SF errors for covariance extraction: {errors}")

    def correlation(left, right):
        if hasattr(correlation_matrix, "loc"):
            try:
                return float(correlation_matrix.loc[left, right])
            except (KeyError, TypeError) as exc:
                raise RuntimeError(
                    f"Fitted SF correlation matrix is missing {left!r}/{right!r}"
                ) from exc
        if isinstance(correlation_matrix, Mapping):
            value = correlation_matrix.get(
                (left, right), correlation_matrix.get((right, left))
            )
            if value is None:
                raise RuntimeError(
                    f"Fitted SF correlation mapping is missing {left!r}/{right!r}"
                )
            return float(value)
        raise TypeError("correlation_matrix must provide .loc or named mapping entries")

    result = {}
    for index, left in enumerate(names):
        for column, right in enumerate(names):
            if errors[index] == 0.0 or errors[column] == 0.0:
                result[(left, right)] = 0.0
                continue
            value = correlation(left, right) * errors[index] * errors[column]
            if not math.isfinite(value):
                raise RuntimeError(
                    f"Non-finite fitted SF covariance for {left!r}/{right!r}: {value}"
                )
            result[(left, right)] = value
    return result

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
    sample_blocks=None,
) -> str:
    coefficients = antisf_coefficients(
        args, wps, jet_flavour, bin_lo, bin_hi,
        yield_reader=yield_reader, sample_blocks=sample_blocks,
    )
    expression = "(1"
    for wp in wps:
        wp_str = str(wp)
        wp_param = pcbt_wp_for_sf_param(args, jet_flavour, wp_str)
        if wp_str not in coefficients.pass_coefficients:
            raise RuntimeError(
                f"Missing anti-SF coefficient for flavour={jet_flavour}, WP={wp_str}, "
                f"pT=[{bin_lo},{bin_hi})"
            )
        coeff = float(coefficients.pass_coefficients[wp_str])
        expression += f"-(SF{jet_flavour}_pcbt{wp_param}_{bin_lo}_{bin_hi}*{coeff:.17g})"

    expression += f")/({coefficients.fail_efficiency:.17g})"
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
