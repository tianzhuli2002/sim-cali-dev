"""Small, reusable fit-versus-generator truth comparison helpers.

The truth point is obtained from :mod:`config_tools.truth_reference`; this
module only resolves the fitted value and calculates explicitly named closure
residuals.  The canonical displayed pull is the combined fit/truth pull,
matching the existing truth-reference plotting code.
"""

from __future__ import annotations

import math
from dataclasses import asdict
from pathlib import Path

from config_tools import truth_reference
from plot_tools.sf_result_lookup import resolve_sf_point


def compare_fit_to_truth(
    fit_value: float,
    fit_error: float,
    truth: truth_reference.TruthSFPoint,
) -> dict:
    """Return machine-readable residuals for one fitted SF point."""
    fit_value = float(fit_value)
    fit_error = abs(float(fit_error))
    if not all(math.isfinite(value) for value in (fit_value, fit_error, truth.ratio, truth.ratio_error)):
        raise ValueError("Fit and truth SF values/errors must be finite")
    residual = fit_value - truth.ratio
    combined_sigma = math.hypot(fit_error, truth.ratio_error)
    return {
        **asdict(truth),
        "fit_value": fit_value,
        "fit_error": fit_error,
        "residual": residual,
        "relative_residual": fit_value / truth.ratio - 1.0 if truth.ratio else math.nan,
        "fit_only_pull": residual / fit_error if fit_error else math.nan,
        "combined_pull": residual / combined_sigma if combined_sigma else math.nan,
        # ``pull`` is intentionally the convention used by plotsf and the
        # existing reference-difference tables.
        "pull": residual / combined_sigma if combined_sigma else math.nan,
    }


def compare_pcbt_fit_to_truth(
    args,
    result_file: str | Path,
    flavour: str,
    wp: str,
    bin_lo: int,
    bin_hi: int,
    parameter_name: str,
    *,
    scope: str = "global_ttbar",
) -> dict:
    """Resolve one exact fitted/fixed SF and compare it to canonical truth."""
    fit_value, fit_error = resolve_sf_point(
        args, flavour, wp, bin_lo, bin_hi, parameter_name, result_file
    )
    truth = truth_reference.truth_sf_pcbt(
        args, flavour, wp, bin_lo, bin_hi, scope=scope
    )
    return compare_fit_to_truth(fit_value, fit_error, truth)

