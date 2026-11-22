"""Profile-aware truth-reference helpers for closure configurations.

This module owns the source policy for generator-truth SF references.  The
calling code still decides where a reference is used, but the profile-to-sample
mapping lives here so config generation and plotting do not drift apart.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
import hashlib
import math

import config_tools.effmc_utils as effmc_utils
import config_tools.fit_paths as fit_paths
import config_tools.samples_utils as samples_utils
from config_tools.parameter_policy import dedupe_preserve_order
from config_tools.fit_model import resolved_source_stem
from pathlib import Path

from sample_naming import EXACT_SUBSET_PROOF_FILES, SOURCE_REGISTRY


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


def _ttbar_truth_source_plans(args):
    """Return fit-affected nominal/alternative source components.

    Ordinary ttbar samples are returned unchanged. For the explicitly routed
    corrected-Sherpa source, the fitted response acts on Sherpa SL while the
    Py8 DL component is fixed. Its truth reference therefore compares Sherpa
    SL to the matching Py8 SL component (inclusive Py8 minus the fixed Py8 DL).
    The negative coefficient denotes subtraction of that known subset; Sumw2
    is subtracted as for the event-level disjoint component construction.
    """
    nominal = source_samples(args, "ttbar_sl", "nominal")
    alternative = source_samples(args, "ttbar_sl", "alt")
    owners = getattr(args, "sample_owners", {})
    # Z yield/template owners do not imply a calibrated/fixed ttbar split.
    if not {"ttbar_calibrated", "ttbar_fixed"}.intersection(owners):
        return [(sample, 1.0) for sample in nominal], [(sample, 1.0) for sample in alternative], "ttbar configured response population"
    if not {"ttbar_calibrated", "ttbar_fixed"} <= set(owners):
        raise RuntimeError("Corrected ttbar truth routing requires both ttbar_calibrated and ttbar_fixed owners")

    model = samples_utils._fit_model(args)
    nominal_base = samples_utils.strip_run_tag(model.ttbar_sl.nominal_source)
    alternative_base = samples_utils.strip_run_tag(model.ttbar_sl.alternative_source)
    composite = SOURCE_REGISTRY.get(nominal_base)
    if composite is None or len(composite.components) != 2:
        raise RuntimeError(f"Explicit ttbar source owners require a two-component registered source, got {nominal_base!r}")
    calibrated_base, fixed_base = composite.components
    if (samples_utils.strip_run_tag(owners["ttbar_calibrated"]) != calibrated_base
            or samples_utils.strip_run_tag(owners["ttbar_fixed"]) != fixed_base):
        raise RuntimeError(
            f"Corrected ttbar truth owners do not match {nominal_base}: "
            f"expected {(calibrated_base, fixed_base)}, got "
            f"{(owners['ttbar_calibrated'], owners['ttbar_fixed'])}"
        )
    if nominal_base not in [samples_utils.strip_run_tag(sample) for sample in nominal]:
        raise RuntimeError(f"Nominal ttbar truth source list omits its primary source {nominal_base}")
    if alternative_base not in [samples_utils.strip_run_tag(sample) for sample in alternative]:
        raise RuntimeError(f"Alternative ttbar truth source list omits its primary source {alternative_base}")

    calibrated = resolved_source_stem(owners["ttbar_calibrated"], args.isRun2)
    fixed = resolved_source_stem(owners["ttbar_fixed"], args.isRun2)
    nominal_plan = [
        (calibrated if samples_utils.strip_run_tag(sample) == nominal_base else sample, 1.0)
        for sample in nominal
    ]

    alternative_info = SOURCE_REGISTRY.get(alternative_base)
    fixed_info = SOURCE_REGISTRY.get(fixed_base)
    if (alternative_info is None or fixed_info is None
            or alternative_info.topology != "ttbar"
            or "inclusive non-allhad SL+DL process" not in alternative_info.process_semantics
            or alternative_info.generator != fixed_info.generator):
        raise RuntimeError(
            "Cannot form a fit-affected corrected-Sherpa truth reference: "
            f"alternative={alternative_base!r}, fixed component={fixed_base!r}; "
            "the alternative must be the matching inclusive SL+DL generator"
        )
    proven = EXACT_SUBSET_PROOF_FILES.get((alternative_base, fixed_base))
    if proven is None:
        raise RuntimeError(
            "Cannot compute fit-affected corrected-Sherpa truth from the configured "
            f"inclusive alternative {alternative_base!r}: subtracting fixed component "
            f"{fixed_base!r} requires a registered exact-subset proof "
            "(sample_naming.EXACT_SUBSET_PROOF_FILES). The inclusive alternative truth "
            "is a separate quantity and must not be used as the truth of the "
            "Sherpa-SL-only fitted response."
        )
    _require_proven_subset_files(args, proven)
    # Exact subset: SumW and SumW2 of the SL part are inclusive minus fixed DL.
    alternative_plan = [(sample, 1.0) for sample in alternative] + [(fixed, -1.0)]
    return (
        nominal_plan,
        alternative_plan,
        f"ttbar SL response: {calibrated_base} vs {alternative_base} - {fixed_base}",
    )


def _require_proven_subset_files(args, proven):
    """The subset proof covers specific event populations: require exactly those input files."""
    split_dir = Path(fit_paths.split_dir_for_args(args))
    for name, sha256 in proven.items():
        path = split_dir / name
        if not path.is_file():
            raise FileNotFoundError(f"Exact-subset input is missing: {path}")
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            for block in iter(lambda: handle.read(1 << 20), b""):
                digest.update(block)
        if digest.hexdigest() != sha256:
            raise RuntimeError(
                f"{path} (sha256 {digest.hexdigest()}) is not the file covered by the registered "
                f"exact-subset proof (sha256 {sha256}); inclusive - fixed component would not be the "
                "SL population of this input. Use the proven production (mc_generators_16_10) or "
                "register a proof for this one."
            )


def _sum_ttbar_truth_yields(args, plan, flavour, wp, bin_lo, bin_hi, scope, sample_blocks=None):
    total = [0.0, 0.0, 0.0, 0.0]
    for source, coefficient in plan:
        point = effmc_utils.ttbar_scope_pass_fail_yields(
            flavour, args, wp, bin_lo, bin_hi, scope=scope,
            sample_names=[source], sample_blocks=sample_blocks,
        )
        total = [value + coefficient * addition for value, addition in zip(total, point)]
    for index in (2, 3):
        if total[index] < 0.0:
            raise RuntimeError(
                f"Negative corrected-Sherpa truth Sumw2 after component subtraction: "
                f"flavour={flavour}, WP={wp}, pT=[{bin_lo},{bin_hi}), "
                f"component={index}, value={total[index]}"
            )
    return tuple(total)


def _efficiency_from_yields(yields, context):
    efficiency, error = effmc_utils.weighted_efficiency(*yields)
    efficiency, error = float(efficiency), abs(float(error))
    if efficiency <= 0.0 or not math.isfinite(efficiency) or not math.isfinite(error):
        raise RuntimeError(f"Invalid truth efficiency for {context}: {efficiency} +/- {error}")
    return efficiency, error


def truth_sf_pcbt(
    args,
    flavour: str,
    wp: str,
    bin_lo: int,
    bin_hi: int,
    scope: str = "global_ttbar",
    sample_blocks=None,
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
        response_population = regime
        if regime == "combined" and {"ttbar_calibrated", "ttbar_fixed"} <= set(getattr(args, "sample_owners", {})):
            nominal_plan, alternative_plan, ttbar_population = _ttbar_truth_source_plans(args)
            pooled = []
            for kind, plan in (("nominal", nominal_plan), ("alt", alternative_plan)):
                total = list(_sum_ttbar_truth_yields(
                    args, plan, flavour, wp, bin_lo, bin_hi, scope, sample_blocks
                ))
                for source in source_samples(args, "zll", kind):
                    point = effmc_utils._zll_truth_interval_pass_fail_point(
                        args, source, flavour, str(wp), bin_lo, bin_hi
                    )
                    total = [value + addition for value, addition in zip(total, point)]
                pooled.append(_efficiency_from_yields(total, f"combined/{kind}/{flavour}/WP{wp}/[{bin_lo},{bin_hi})"))
            (nominal_efficiency, nominal_error), (alternative_efficiency, alternative_error) = pooled
            response_population = f"combined fit-affected pooled probes: {ttbar_population}; Zll configured sources"
        elif regime == "ttbar_sl" and getattr(args, "sample_owners", {}):
            nominal_plan, alternative_plan, response_population = _ttbar_truth_source_plans(args)
            nominal_efficiency, nominal_error = _efficiency_from_yields(
                _sum_ttbar_truth_yields(args, nominal_plan, flavour, wp, bin_lo, bin_hi, scope, sample_blocks),
                f"{response_population}/nominal/{flavour}/WP{wp}/[{bin_lo},{bin_hi})",
            )
            alternative_efficiency, alternative_error = _efficiency_from_yields(
                _sum_ttbar_truth_yields(args, alternative_plan, flavour, wp, bin_lo, bin_hi, scope, sample_blocks),
                f"{response_population}/alternative/{flavour}/WP{wp}/[{bin_lo},{bin_hi})",
            )
        else:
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
                sample_blocks=sample_blocks,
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
                sample_blocks=sample_blocks,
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
            f"source={response_population}: "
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
            source=response_population,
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
    sample_blocks=None,
) -> tuple[float, float]:
    """Compatibility view of :func:`truth_sf_pcbt`."""
    point = truth_sf_pcbt(
        args, flavour, wp, bin_lo, bin_hi, scope=scope,
        sample_blocks=sample_blocks,
    )
    return point.ratio, point.ratio_error


def truth_sf_ratio_pcbt(
    args,
    flavour: str,
    wp: str,
    bin_lo: int,
    bin_hi: int,
    scope: str = "global_ttbar",
    sample_blocks=None,
) -> float:
    """Return only the central alt/nominal ratio."""

    value, _ = truth_sf_ratio_pcbt_with_error(
        args,
        flavour,
        wp,
        bin_lo,
        bin_hi,
        scope=scope,
        sample_blocks=sample_blocks,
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
    sample_blocks=None,
) -> TruthSFPoint:
    """Return an explicitly inclusive truth SF for selected PCBT intervals.

    This is a reported inclusive reference. Do not substitute it for an
    exclusive SF unless the fitted parameter acts on this union. The numerator
    is formed by summing selected physical interval yields first; the
    denominator is the complete canonical PCBT population.
    """
    intervals = tuple(dict.fromkeys(str(wp) for wp in wps))
    if not intervals:
        raise ValueError("truth_sf_union_pcbt requires at least one PCBT interval")
    regime = source_regime(args)

    if regime == "ttbar_sl" and getattr(args, "sample_owners", {}):
        nominal_plan, alternative_plan, response_population = _ttbar_truth_source_plans(args)

        def union_yields(plan):
            first = intervals[0]
            reference = _sum_ttbar_truth_yields(
                args, plan, flavour, first, bin_lo, bin_hi, scope, sample_blocks
            )
            pass_sumw = pass_sumw2 = 0.0
            for wp in intervals:
                point = _sum_ttbar_truth_yields(
                    args, plan, flavour, wp, bin_lo, bin_hi, scope, sample_blocks
                )
                pass_sumw += point[0]
                pass_sumw2 += point[2]
            return (
                pass_sumw,
                reference[0] + reference[1] - pass_sumw,
                pass_sumw2,
                reference[2] + reference[3] - pass_sumw2,
            )

        nominal = union_yields(nominal_plan)
        alternative = union_yields(alternative_plan)
        nominal_eff, nominal_error = effmc_utils.weighted_efficiency(*nominal)
        alternative_eff, alternative_error = effmc_utils.weighted_efficiency(*alternative)
        if nominal_eff <= 0.0:
            raise ZeroDivisionError(
                f"Nominal corrected-Sherpa union efficiency is <= 0 for "
                f"flavour={flavour}, WPs={intervals}, pT=[{bin_lo},{bin_hi})"
            )
        ratio = alternative_eff / nominal_eff
        ratio_error = math.sqrt(
            (alternative_error / nominal_eff) ** 2
            + (alternative_eff * nominal_error / nominal_eff**2) ** 2
        )
        return TruthSFPoint(
            flavour=str(flavour), wp="+".join(intervals),
            bin_lo=int(bin_lo), bin_hi=int(bin_hi),
            source=response_population + " (inclusive union)",
            eff_nom=nominal_eff, eff_nom_error=nominal_error,
            eff_alt=alternative_eff, eff_alt_error=alternative_error,
            ratio=ratio, ratio_error=ratio_error,
        )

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
                sample_blocks=sample_blocks,
            )
            pass_sumw = 0.0
            pass_sumw2 = 0.0
            for wp in intervals:
                point = effmc_utils._ttbar_scope_pass_fail_point(
                    flavour, args, wp, bin_lo, bin_hi, sample, args.reco_alg,
                    scope=scope,
                    sample_blocks=sample_blocks,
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
    sample_blocks=None,
) -> float:
    return truth_sf_union_pcbt(
        args, flavour, wps, bin_lo, bin_hi, scope=scope,
        sample_blocks=sample_blocks,
    ).ratio


def population_truth_efficiencies(args, flavour, bin_lo, bin_hi, population, wps, sample_blocks=None):
    """Nominal and alternative (efficiency, error) per interval for one response population.

    The 100-90 truth is population specific: the bLep, W1, W2 and Z probes have
    different compositions, so no pooled ratio is the truth of any one of them.
    Corrected-Sherpa subtraction follows the same plans as the global reference.
    """
    if population not in {"blep", "w1", "w2", "zll"}:
        raise ValueError(f"Unknown response population {population!r}")
    if population == "zll":
        plans = tuple(
            [(stem, 1.0) for stem in source_samples(args, "zll", kind)]
            for kind in ("nominal", "alt")
        )
    else:
        plans = _ttbar_truth_source_plans(args)[:2]
    result = {}
    for kind, plan in zip(("nominal", "alternative"), plans):
        result[kind] = {}
        for wp in wps:
            total = [0.0, 0.0, 0.0, 0.0]
            for source, coefficient in plan:
                if population == "blep":
                    point = effmc_utils.ttbar_scope_pass_fail_yields(
                        flavour, args, wp, bin_lo, bin_hi, scope="electron_blep",
                        sample_names=[source], sample_blocks=sample_blocks,
                    )
                elif population == "zll":
                    point = effmc_utils._zll_truth_interval_pass_fail_point(
                        args, source, flavour, wp, bin_lo, bin_hi
                    )
                else:
                    points = effmc_utils._wprobe_sample_block_bin_points(
                        args, source, flavour, bin_lo, bin_hi,
                        sample_blocks=sample_blocks, role=int(population[1]),
                    )
                    passing = points[str(wp)]
                    failing = [value for state, value in points.items() if state != str(wp)]
                    point = (passing[0], sum(v[0] for v in failing),
                             passing[1], sum(v[1] for v in failing))
                total = [value + coefficient * addition for value, addition in zip(total, point)]
            if total[2] < 0.0 or total[3] < 0.0:
                raise RuntimeError(
                    f"Negative truth Sumw2 for {population}/{flavour}/WP{wp}/[{bin_lo},{bin_hi}): {total}"
                )
            result[kind][str(wp)] = _efficiency_from_yields(
                total, f"{population}/{kind}/{flavour}/WP{wp}/[{bin_lo},{bin_hi})"
            )
    return result


def population_truth_sf(args, flavour, wp, bin_lo, bin_hi, population, sample_blocks=None):
    """Return the direct alt/nominal (ratio, error) of one interval in one population."""
    efficiencies = population_truth_efficiencies(
        args, flavour, bin_lo, bin_hi, population, [str(wp)], sample_blocks
    )
    nominal, nominal_error = efficiencies["nominal"][str(wp)]
    alternative, alternative_error = efficiencies["alternative"][str(wp)]
    ratio = alternative / nominal
    return ratio, ratio * math.hypot(alternative_error / alternative, nominal_error / nominal)


def ttbar_truth_sf_point(
    args,
    flavour: str,
    wp: str,
    bin_lo: int,
    bin_hi: int,
    *,
    scope: str = "global_ttbar",
    sample_blocks=None,
) -> dict:
    """Return a complete scoped ttbar truth-SF point with Sumw2 provenance."""
    if source_regime(args) != "ttbar_sl":
        raise ValueError("Scoped ttbar truth points require calibration profile 'ttbar_sl'")
    nominal_samples = dedupe_preserve_order(source_samples(args, "ttbar_sl", "nominal"))
    alternative_samples = dedupe_preserve_order(source_samples(args, "ttbar_sl", "alt"))
    nominal_plan, alternative_plan, response_population = _ttbar_truth_source_plans(args)
    nominal = _sum_ttbar_truth_yields(
        args, nominal_plan, flavour, wp, bin_lo, bin_hi, scope, sample_blocks
    )
    alternative = _sum_ttbar_truth_yields(
        args, alternative_plan, flavour, wp, bin_lo, bin_hi, scope, sample_blocks
    )
    nominal_efficiency, nominal_uncertainty = effmc_utils.weighted_efficiency(*nominal)
    alternative_efficiency, alternative_uncertainty = effmc_utils.weighted_efficiency(*alternative)
    if nominal_efficiency <= 0.0:
        raise ZeroDivisionError(
            f"Nominal efficiency is <= 0 for {scope}/{flavour}/{wp}/[{bin_lo},{bin_hi})"
        )
    truth_sf = alternative_efficiency / nominal_efficiency
    truth_sf_uncertainty = math.sqrt(
        (alternative_uncertainty / nominal_efficiency) ** 2
        + (alternative_efficiency * nominal_uncertainty / nominal_efficiency**2) ** 2
    )
    populations = {
        "global_ttbar": ("electron_bLep", "muon_W1", "muon_W2"),
        "muon_wprobe": ("muon_W1", "muon_W2"),
        "electron_blep": ("electron_bLep",),
    }[scope]
    sources = []
    for kind, plan in (("nominal", nominal_plan), ("alternative", alternative_plan)):
        for sample, coefficient in plan:
            for population in populations:
                source = (
                    "fitted electron pTSplits"
                    if population == "electron_bLep"
                    else "pTSplits/efficiencyInputs W1/W2 marginal"
                )
                sources.append(
                    f"{kind}:{coefficient:+g}:splitByPt/{sample}.root::{source}::"
                    f"WP{wp}:{flavour}:pt{bin_lo}to{bin_hi}"
                )
    return {
        "scope": scope,
        "response_population": response_population,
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
