"""Truth/CDI reference helpers for scale-factor comparison plotting."""

from __future__ import annotations

import math

from messages import warn
import config_tools.truth_reference as truth_reference
from plot_tools.readCDI import get_cdi_sf_err_for_light_bin


_PULL_WARNED: set[tuple[str, str, str]] = set()


def _finite(value) -> bool:
    try:
        return math.isfinite(float(value))
    except (TypeError, ValueError):
        return False


def resolve_comparison_mode(requested: str, fit_args) -> str:
    requested = str(requested or "auto").strip().lower()
    if requested not in {"auto", "truth", "cdi", "none"}:
        raise ValueError(f"comparison must be auto, truth, cdi, or none; got {requested!r}")
    if requested != "auto":
        return requested
    configured = getattr(fit_args, "plot_reference_resolved", None)
    if configured in {"truth", "cdi", "none"}:
        print(f"INFO: plotting.reference=auto resolved to {configured}")
        return configured
    if getattr(fit_args, "fit_target", "") == "alt_mc":
        print("INFO: comparison=auto resolved to truth")
        return "truth"
    print("INFO: comparison=auto resolved to none")
    return "none"


def reference_for_point(
    mode: str,
    row: dict,
    fit_args,
    reference_args=None,
    *,
    allow_missing=False,
) -> tuple[str, float, float]:
    if mode == "none":
        return "none", math.nan, math.nan

    args = reference_args or fit_args
    flavour = row["flavour"]
    wp = str(row["wp"])
    low = row["pt_low"]
    high = row["pt_high"]

    try:
        if mode == "truth":
            point = truth_reference.truth_sf_pcbt(
                args,
                flavour,
                wp,
                low,
                high,
            )
            return "truth", float(point.ratio), float(point.ratio_error)

        if mode == "cdi":
            result = get_cdi_sf_err_for_light_bin(args, flavour, wp, low, high)
            if result is None:
                raise RuntimeError("no CDI record matched the configured strategy")
            return "cdi", float(result[0]), float(result[1])
    except Exception as exc:
        context = f"{mode} reference for {flavour} WP{wp} pT={low:g}-{high:g}"
        if not allow_missing:
            raise RuntimeError(f"Missing {context}") from exc
        warn(f"Missing {context}: {exc}")
        return mode, math.nan, math.nan

    raise ValueError(mode)


def populate_reference_differences(row: dict) -> dict:
    """Populate residual, relative residual and pull columns in-place."""

    sf = row.get("sf")
    sf_error = row.get("sf_error")
    reference = row.get("reference_sf")
    reference_error = row.get("reference_error")

    if not (_finite(sf) and _finite(sf_error) and _finite(reference)):
        for key in (
            "delta",
            "delta_error",
            "relative_delta",
            "relative_delta_error",
            "pull",
            "pull_total_uncertainty",
            "pull_fit_uncertainty",
            "within_fit_1sigma",
            "within_fit_2sigma",
        ):
            row[key] = math.nan
        row["closure_eligible"] = False
        return row

    sf = float(sf)
    sf_error = abs(float(sf_error))
    reference = float(reference)
    row["delta"] = sf - reference
    row["relative_delta"] = sf / reference - 1.0 if reference != 0.0 else math.nan

    if _finite(reference_error):
        reference_error = abs(float(reference_error))
        denominator = math.hypot(sf_error, reference_error)
        row["delta_error"] = denominator
        row["relative_delta_error"] = (
            math.hypot(
                sf_error / reference,
                sf * reference_error / reference**2,
            )
            if reference != 0.0
            else math.nan
        )
    else:
        denominator = sf_error
        row["delta_error"] = sf_error
        row["relative_delta_error"] = sf_error / abs(reference) if reference != 0.0 else math.nan
        key = (str(row.get("reference_type", "")), str(row.get("flavour", "")), str(row.get("wp", "")))
        if key[0] != "none" and key not in _PULL_WARNED:
            warn(
                f"{key[0]} reference uncertainty unavailable for {key[1]} WP{key[2]}; "
                "pull uses fit uncertainty only."
            )
            _PULL_WARNED.add(key)

    # Existing reference-aware pull.  Keep this definition for backwards
    # compatibility: when the reference uncertainty is available it uses
    # sqrt(sigma_fit^2 + sigma_reference^2).
    row["pull"] = (
        row["delta"] / denominator
        if denominator > 0.0
        else math.nan
    )
    row["pull_total_uncertainty"] = row["pull"]

    # Calibration-closure diagnostic using the fitted uncertainty only:
    #
    #   pull_fit = (SF_fit - SF_reference) / sigma_fit
    #
    # This answers the distinct question "does the fitted interval contain
    # the central truth/reference SF?".
    #
    # A declared fixed parameter has sigma_fit == 0 and must NOT be treated
    # as an infinitely precise fitted closure measurement.
    fit_closure_eligible = (
        math.isfinite(sf_error)
        and sf_error > 0.0
    )

    row["closure_eligible"] = fit_closure_eligible

    if fit_closure_eligible:
        fit_pull = row["delta"] / sf_error
        row["pull_fit_uncertainty"] = fit_pull
        # Treat an exact boundary as inside despite the final floating-point
        # division occasionally producing 1+O(1e-15) or 2+O(1e-15).
        row["within_fit_1sigma"] = (
            abs(fit_pull) <= 1.0
            or math.isclose(abs(fit_pull), 1.0, rel_tol=0.0, abs_tol=1.0e-12)
        )
        row["within_fit_2sigma"] = (
            abs(fit_pull) <= 2.0
            or math.isclose(abs(fit_pull), 2.0, rel_tol=0.0, abs_tol=1.0e-12)
        )
    else:
        row["pull_fit_uncertainty"] = math.nan
        row["within_fit_1sigma"] = math.nan
        row["within_fit_2sigma"] = math.nan

    return row


def add_reference_columns(
    rows: list[dict],
    mode: str,
    fit_args_by_settings: dict,
    reference_args=None,
    *,
    allow_missing=False,
) -> list[dict]:
    output = []
    for row in rows:
        fit_args = fit_args_by_settings[row["settings_file"]]
        ref_type, ref_sf, ref_error = reference_for_point(
            mode,
            row,
            fit_args,
            reference_args,
            allow_missing=allow_missing,
        )
        enriched = dict(row)
        enriched.update(
            {
                "reference_type": ref_type,
                "source": ref_type,
                "reference_sf": ref_sf,
                "reference_error": ref_error,
                "show_reference_uncertainty": bool(
                    getattr(fit_args, "show_reference_uncertainty", True)
                ),
            }
        )
        output.append(populate_reference_differences(enriched))
    return output
