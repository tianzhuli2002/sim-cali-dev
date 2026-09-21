"""Profile-aware truth-reference helpers for closure configurations.

This module owns the source policy for generator-truth SF references.  The
calling code still decides where a reference is used, but the profile-to-sample
mapping lives here so config generation and plotting do not drift apart.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
import math

import config_tools.effmc_utils as effmc_utils
import config_tools.samples_utils as samples_utils
from config_tools.parameter_policy import dedupe_preserve_order


TRUTH_REFERENCE_LABELS = {
    "ttbar_sl": "ttbar SL alt/nominal",
    "zll": "Z+jets alt/nominal",
    "combined": "combined effective alt/nominal",
}


@dataclass(frozen=True)
class TruthSFPoint:
    """Canonical alternative/nominal SF reference and its provenance."""

    flavour: str
    wp: str
    bin_lo: int
    bin_hi: int
    source: str
    eff_nom: float
    eff_nom_error: float
    eff_alt: float
    eff_alt_error: float
    ratio: float
    ratio_error: float

    def as_dict(self) -> dict:
        return asdict(self)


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
                    with_run_tag=True,
                )
            )
        return dedupe_preserve_order(samples)

    return samples_utils.resolve_yield_source_samples(
        args,
        regime,
        source_kind=source_kind,
        with_run_tag=True,
    )


def truth_sf_pcbt(
    args,
    flavour: str,
    wp: str,
    bin_lo: int,
    bin_hi: int,
    scope: str = "global_ttbar",
) -> TruthSFPoint:
    """Return the canonical alt/nominal PCBT truth-SF point."""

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
        (
            nominal_efficiency,
            nominal_error,
        ) = effmc_utils.get_mc_eff_pt_sim(
            flavour,
            args,
            wp,
            bin_lo,
            bin_hi,
            sample_names=dedupe_preserve_order(nominal_samples),
            truth_scope=scope,
            canonical_truth=True,
        )

        (
            alternative_efficiency,
            alternative_error,
        ) = effmc_utils.get_mc_eff_pt_sim(
            flavour,
            args,
            wp,
            bin_lo,
            bin_hi,
            sample_names=dedupe_preserve_order(alternative_samples),
            truth_scope=scope,
            canonical_truth=True,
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
            f"scope={scope}: "
            f"eff_nom="
            f"{nominal_efficiency:.6f}"
            f" ± {nominal_error:.6f}, "
            f"eff_alt="
            f"{alternative_efficiency:.6f}"
            f" ± {alternative_error:.6f}, "
            f"ratio={ratio:.6f}"
            f" ± {ratio_error:.6f}"
        )

        return TruthSFPoint(
            flavour=str(flavour),
            wp=str(wp),
            bin_lo=int(bin_lo),
            bin_hi=int(bin_hi),
            source=regime,
            eff_nom=nominal_efficiency,
            eff_nom_error=nominal_error,
            eff_alt=alternative_efficiency,
            eff_alt_error=alternative_error,
            ratio=ratio,
            ratio_error=ratio_error,
        )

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


def truth_sf_ratio_pcbt_with_error(
    args,
    flavour: str,
    wp: str,
    bin_lo: int,
    bin_hi: int,
    scope: str = "global_ttbar",
) -> tuple[float, float]:
    """Compatibility view of :func:`truth_sf_pcbt`."""
    point = truth_sf_pcbt(args, flavour, wp, bin_lo, bin_hi, scope=scope)
    return point.ratio, point.ratio_error


def truth_sf_ratio_pcbt(
    args,
    flavour: str,
    wp: str,
    bin_lo: int,
    bin_hi: int,
    scope: str = "global_ttbar",
) -> float:
    """Return only the central alt/nominal ratio."""

    value, _ = truth_sf_ratio_pcbt_with_error(
        args,
        flavour,
        wp,
        bin_lo,
        bin_hi,
        scope=scope,
    )

    return value


def truth_sf_union_pcbt(
    args,
    flavour: str,
    wps: tuple[str, ...],
    bin_lo: int,
    bin_hi: int,
    *,
    scope: str = "global_ttbar",
) -> TruthSFPoint:
    """Return the exact truth SF for a union of canonical PCBT intervals.

    The numerator is formed by summing the selected physical interval yields
    first; the denominator is the complete canonical PCBT population.  This
    is the reference for a genuinely shared SF parameter, and is deliberately
    not an arithmetic average of the individual interval ratios.
    """
    intervals = tuple(dict.fromkeys(str(wp) for wp in wps))
    if not intervals:
        raise ValueError("truth_sf_union_pcbt requires at least one PCBT interval")
    regime = source_regime(args)

    def source_point(sample: str) -> tuple[float, float, float, float]:
        sample_regime = effmc_utils._sample_regime(args, sample)
        if sample_regime == "zll":
            points = effmc_utils._zll_truth_interval_bin_points(
                args, sample, flavour, int(bin_lo), int(bin_hi)
            )
            missing = [wp for wp in intervals if wp not in points]
            if missing:
                raise RuntimeError(
                    f"Missing canonical Zll PCBT intervals {missing} for sample={sample}"
                )
            pass_sumw = sum(points[wp][0] for wp in intervals)
            pass_sumw2 = sum(points[wp][1] for wp in intervals)
            total_sumw = sum(value for value, _ in points.values())
            total_sumw2 = sum(value for _, value in points.values())
            return pass_sumw, total_sumw - pass_sumw, pass_sumw2, total_sumw2 - pass_sumw2

        if sample_regime == "ttbar_sl":
            # The first selected interval supplies the complete denominator;
            # each selected interval contributes its own exact pass yield.
            first = intervals[0]
            reference = effmc_utils._ttbar_scope_pass_fail_point(
                flavour, args, first, bin_lo, bin_hi, sample, args.reco_alg,
                scope=scope,
            )
            pass_sumw = 0.0
            pass_sumw2 = 0.0
            for wp in intervals:
                point = effmc_utils._ttbar_scope_pass_fail_point(
                    flavour, args, wp, bin_lo, bin_hi, sample, args.reco_alg,
                    scope=scope,
                )
                pass_sumw += point[0]
                pass_sumw2 += point[2]
            return pass_sumw, reference[0] + reference[1] - pass_sumw, pass_sumw2, reference[2] + reference[3] - pass_sumw2

        raise RuntimeError(f"Unsupported truth-SF sample regime {sample_regime!r}")

    nominal_samples = source_samples(args, regime, "nominal")
    alternative_samples = source_samples(args, regime, "alt")
    nominal = [0.0, 0.0, 0.0, 0.0]
    alternative = [0.0, 0.0, 0.0, 0.0]
    for sample in nominal_samples:
        point = source_point(sample)
        nominal = [value + addition for value, addition in zip(nominal, point)]
    for sample in alternative_samples:
        point = source_point(sample)
        alternative = [value + addition for value, addition in zip(alternative, point)]

    nominal_eff, nominal_error = effmc_utils.weighted_efficiency(*nominal)
    alternative_eff, alternative_error = effmc_utils.weighted_efficiency(*alternative)
    if nominal_eff <= 0.0:
        raise ZeroDivisionError(
            f"Nominal union efficiency is <= 0 for flavour={flavour}, "
            f"WPs={intervals}, pT=[{bin_lo},{bin_hi})"
        )
    ratio = alternative_eff / nominal_eff
    ratio_error = math.sqrt(
        (alternative_error / nominal_eff) ** 2
        + (alternative_eff * nominal_error / nominal_eff**2) ** 2
    )
    return TruthSFPoint(
        flavour=str(flavour),
        wp="+".join(intervals),
        bin_lo=int(bin_lo),
        bin_hi=int(bin_hi),
        source=regime,
        eff_nom=nominal_eff,
        eff_nom_error=nominal_error,
        eff_alt=alternative_eff,
        eff_alt_error=alternative_error,
        ratio=ratio,
        ratio_error=ratio_error,
    )


def truth_sf_union_ratio_pcbt(
    args,
    flavour: str,
    wps: tuple[str, ...],
    bin_lo: int,
    bin_hi: int,
    *,
    scope: str = "global_ttbar",
) -> float:
    return truth_sf_union_pcbt(
        args, flavour, wps, bin_lo, bin_hi, scope=scope
    ).ratio


def ttbar_truth_sf_point(
    args,
    flavour: str,
    wp: str,
    bin_lo: int,
    bin_hi: int,
    *,
    scope: str = "global_ttbar",
) -> dict:
    """Return a complete scoped ttbar truth-SF point with Sumw2 provenance."""
    if source_regime(args) != "ttbar_sl":
        raise ValueError("Scoped ttbar truth points require calibration profile 'ttbar_sl'")
    nominal_samples = dedupe_preserve_order(source_samples(args, "ttbar_sl", "nominal"))
    alternative_samples = dedupe_preserve_order(source_samples(args, "ttbar_sl", "alt"))
    nominal = effmc_utils.ttbar_scope_pass_fail_yields(
        flavour, args, wp, bin_lo, bin_hi,
        scope=scope, sample_names=nominal_samples,
    )
    alternative = effmc_utils.ttbar_scope_pass_fail_yields(
        flavour, args, wp, bin_lo, bin_hi,
        scope=scope, sample_names=alternative_samples,
    )
    nominal_efficiency, nominal_uncertainty = effmc_utils.weighted_efficiency(*nominal)
    alternative_efficiency, alternative_uncertainty = effmc_utils.weighted_efficiency(*alternative)
    if nominal_efficiency <= 0.0:
        raise ZeroDivisionError(
            f"Nominal efficiency is <= 0 for {scope}/{flavour}/{wp}/[{bin_lo},{bin_hi})"
        )
    # Preserve the established six-decimal efficiency interface used by the
    # default truth reference.  The unrounded efficiencies and Sumw/Sumw2 are
    # still exported above for exact provenance.
    nominal_for_reference = float(f"{nominal_efficiency:.6f}")
    alternative_for_reference = float(f"{alternative_efficiency:.6f}")
    nominal_uncertainty_for_reference = float(f"{nominal_uncertainty:.6f}")
    alternative_uncertainty_for_reference = float(f"{alternative_uncertainty:.6f}")
    truth_sf = alternative_for_reference / nominal_for_reference
    truth_sf_uncertainty = math.sqrt(
        (alternative_uncertainty_for_reference / nominal_for_reference) ** 2
        + (alternative_for_reference * nominal_uncertainty_for_reference / nominal_for_reference**2) ** 2
    )
    populations = {
        "global_ttbar": ("electron_bLep", "muon_W1", "muon_W2"),
        "muon_wprobe": ("muon_W1", "muon_W2"),
        "electron_blep": ("electron_bLep",),
    }[scope]
    sources = []
    for kind, samples in (("nominal", nominal_samples), ("alternative", alternative_samples)):
        for sample in samples:
            for population in populations:
                source = (
                    "fitted electron pTSplits"
                    if population == "electron_bLep"
                    else "pTSplits/efficiencyInputs W1/W2 marginal"
                )
                sources.append(
                    f"{kind}:splitByPt/{sample}.root::{source}::"
                    f"WP{wp}:{flavour}:pt{bin_lo}to{bin_hi}"
                )
    return {
        "scope": scope,
        "flavour": flavour,
        "pcbt_interval": str(wp),
        "pt_interval": f"[{bin_lo},{bin_hi})",
        "nominal_pass": nominal[0],
        "nominal_fail": nominal[1],
        "nominal_pass_sumw2": nominal[2],
        "nominal_fail_sumw2": nominal[3],
        "alternative_pass": alternative[0],
        "alternative_fail": alternative[1],
        "alternative_pass_sumw2": alternative[2],
        "alternative_fail_sumw2": alternative[3],
        "nominal_efficiency": nominal_efficiency,
        "nominal_efficiency_uncertainty": nominal_uncertainty,
        "alternative_efficiency": alternative_efficiency,
        "alternative_efficiency_uncertainty": alternative_uncertainty,
        "truth_sf": truth_sf,
        "truth_sf_uncertainty": truth_sf_uncertainty,
        "source_histograms": ";".join(sources),
    }
