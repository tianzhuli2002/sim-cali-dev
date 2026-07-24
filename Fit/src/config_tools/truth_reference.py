"""Profile-aware truth-reference helpers for closure configurations.

This module owns the source policy for generator-truth SF references.  The
calling code still decides where a reference is used, but the profile-to-sample
mapping lives here so config generation and plotting do not drift apart.
"""

from __future__ import annotations

import copy
import math

import config_tools.effmc_utils as effmc_utils
import config_tools.samples_utils as samples_utils
from config_tools.parameter_policy import dedupe_preserve_order


TRUTH_REFERENCE_LABELS = {
    "ttbar_sl": "ttbar SL alt/nominal",
    "zll": "Z+jets alt/nominal",
    "combined": "combined effective alt/nominal",
}


def source_regime(args) -> str:
    """Return the calibration regime used for fixed-SF truth references."""
    profile = getattr(args, "calibration_profile", None)
    model = getattr(args, "fit_model", None)
    if model is not None:
        profile = getattr(model, "calibration_profile", profile)

    if profile in TRUTH_REFERENCE_LABELS:
        return profile
    raise ValueError(f"Cannot resolve fix_to_truth SF source for profile='{profile}'")


def source_samples(args, regime: str | None = None, source_kind: str = "nominal") -> list[str]:
    """Return nominal or alt MC source samples for truth references.

    For combined closures, this intentionally builds the simultaneous effective
    composition from the ttbar SL and Zll components.
    """
    regime = regime or source_regime(args)
    if source_kind not in {"nominal", "alt"}:
        raise ValueError(f"source_kind must be 'nominal' or 'alt', got {source_kind!r}")

    if regime == "combined":
        samples: list[str] = []
        for component in ("ttbar_sl", "zll"):
            samples.extend(
                samples_utils.resolve_yield_source_samples(
                    args,
                    component,
                    source_kind=source_kind,
                    zjets_only=False,
                    include_fallback=(component == "zll"),
                    with_run_tag=True,
                )
            )
        return dedupe_preserve_order(samples)

    return samples_utils.resolve_yield_source_samples(
        args,
        regime,
        source_kind=source_kind,
        zjets_only=(regime == "zll"),
        include_fallback=(regime == "zll"),
        with_run_tag=True,
    )


def args_for_truth_eff(args, source_kind: str = "nominal"):
    """Return a shallow copy restricted to the explicit truth-reference samples."""

    args_eff = copy.copy(args)
    samples = source_samples(args, source_kind=source_kind)
    if not samples:
        raise RuntimeError(
            f"No {source_kind} truth-reference samples for profile={source_regime(args)}"
        )
    args_eff.samples = ",".join(samples)

    if source_regime(args) != "zll":
        return args_eff

    zjets_only = samples_utils.resolve_yield_source_samples(
        args_eff,
        "zll",
        source_kind="alt" if source_kind == "alt" else "nominal",
        zjets_only=True,
        include_fallback=False,
        with_run_tag=True,
    )
    if not zjets_only:
        raise RuntimeError(
            f"No Z+jets-only {source_kind} truth-reference samples were resolved"
        )
    args_eff.samples = ",".join(zjets_only)
    return args_eff


def contains_zll_alt(args) -> bool:
    return any(
        samples_utils.classify_sample(sample).role == "zll_zjets_alt"
        for sample in samples_utils.sample_tokens(getattr(args, "samples", ""))
    )


def truth_sf_ratio_pcbt_with_error(
    args,
    flavour: str,
    wp: str,
    bin_lo: int,
    bin_hi: int,
) -> tuple[float, float]:
    """Return alt/nominal efficiency ratio and MC statistical error."""

    regime = source_regime(args)

    nominal_samples = source_samples(
        args,
        regime,
        "nominal",
    )
    alternative_samples = source_samples(
        args,
        regime,
        "alt",
    )

    if (
        not nominal_samples
        or not alternative_samples
    ):
        raise RuntimeError(
            "Cannot compute truth SF for "
            f"SF_{flavour} WP={wp} "
            f"pT=[{bin_lo},{bin_hi}]: "
            f"missing {regime} nominal/alt "
            "source samples "
            f"(nominal={nominal_samples}, "
            f"alt={alternative_samples})"
        )

    try:
        args_nominal = copy.copy(args)
        args_nominal.samples = ",".join(
            dedupe_preserve_order(
                nominal_samples
            )
        )

        args_alternative = copy.copy(args)
        args_alternative.samples = ",".join(
            dedupe_preserve_order(
                alternative_samples
            )
        )

        (
            nominal_efficiency,
            nominal_error,
        ) = effmc_utils.get_mc_eff_pt_sim(
            flavour,
            args_nominal,
            wp,
            bin_lo,
            bin_hi,
            zll_alt=False,
        )

        (
            alternative_efficiency,
            alternative_error,
        ) = effmc_utils.get_mc_eff_pt_sim(
            flavour,
            args_alternative,
            wp,
            bin_lo,
            bin_hi,
            zll_alt=(
                regime
                in {"zll", "combined"}
            ),
        )

        nominal_efficiency = float(
            nominal_efficiency
        )
        nominal_error = abs(
            float(nominal_error)
        )
        alternative_efficiency = float(
            alternative_efficiency
        )
        alternative_error = abs(
            float(alternative_error)
        )

        values = {
            "nominal efficiency": (
                nominal_efficiency
            ),
            "nominal error": nominal_error,
            "alternative efficiency": (
                alternative_efficiency
            ),
            "alternative error": (
                alternative_error
            ),
        }

        for label, value in values.items():
            if not math.isfinite(value):
                raise RuntimeError(
                    f"{label} is non-finite: "
                    f"{value}"
                )

        if nominal_efficiency <= 0.0:
            raise ZeroDivisionError(
                "Nominal efficiency is <= 0"
            )

        ratio = (
            alternative_efficiency
            / nominal_efficiency
        )

        ratio_error = math.sqrt(
            (
                alternative_error
                / nominal_efficiency
            ) ** 2
            + (
                alternative_efficiency
                * nominal_error
                / nominal_efficiency ** 2
            ) ** 2
        )

        print(
            "INFO: Truth SF for "
            f"SF_{flavour} WP={wp} "
            f"pT=[{bin_lo},{bin_hi}] "
            f"source={regime}: "
            f"eff_nom="
            f"{nominal_efficiency:.6f}"
            f" ± {nominal_error:.6f}, "
            f"eff_alt="
            f"{alternative_efficiency:.6f}"
            f" ± {alternative_error:.6f}, "
            f"ratio={ratio:.6f}"
            f" ± {ratio_error:.6f}"
        )

        return ratio, ratio_error

    except Exception as exc:
        raise RuntimeError(
            "Failed to compute truth SF ratio for "
            f"flavour={flavour!r}, WP={wp!r}, "
            f"pT=[{bin_lo},{bin_hi}] using "
            f"{regime} sources "
            f"(nominal={nominal_samples}, "
            f"alt={alternative_samples}): "
            f"{exc}"
        ) from exc


def truth_sf_ratio_pcbt(
    args,
    flavour: str,
    wp: str,
    bin_lo: int,
    bin_hi: int,
) -> float:
    """Return only the central alt/nominal ratio."""

    value, _ = truth_sf_ratio_pcbt_with_error(
        args,
        flavour,
        wp,
        bin_lo,
        bin_hi,
    )

    return value
