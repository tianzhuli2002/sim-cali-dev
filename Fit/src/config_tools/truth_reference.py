"""Profile-aware truth-reference helpers for closure configurations.

This module owns the source policy for generator-truth SF references.  The
calling code still decides where a reference is used, but the profile-to-sample
mapping lives here so config generation and plotting do not drift apart.
"""

from __future__ import annotations

import copy
from typing import Iterable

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
        zjets_only=(regime == "zll" and getattr(args, "truth_zjets_only", False)),
        include_fallback=(regime == "zll"),
        with_run_tag=True,
    )


def args_for_truth_eff(args, source_kind: str = "nominal", manifest_sources: Iterable[str] | None = None):
    """Return a shallow-copied args object restricted to truth-reference samples."""
    args_eff = copy.copy(args)
    manifest_sources = [str(s).strip() for s in (manifest_sources or []) if str(s).strip()]
    if manifest_sources:
        args_eff.samples = ",".join(dedupe_preserve_order(manifest_sources))
    else:
        args_eff.samples = ",".join(source_samples(args, source_kind=source_kind)) or getattr(args, "samples", "")

    if getattr(args, "truth_zjets_only", False) is not True:
        return args_eff

    zjets_only = samples_utils.resolve_yield_source_samples(
        args_eff,
        "zll",
        source_kind="alt" if source_kind == "alt" else "nominal",
        zjets_only=True,
        include_fallback=False,
        with_run_tag=True,
    )
    if zjets_only:
        args_eff.samples = ",".join(zjets_only)
    return args_eff


def contains_zll_alt(args) -> bool:
    return any(
        samples_utils.classify_sample(sample).role == "zll_zjets_alt"
        for sample in samples_utils.sample_tokens(getattr(args, "samples", ""))
    )


def truth_sf_ratio_pcbt(args, flavour: str, wp: str, bin_lo: int, bin_hi: int) -> float:
    """Compute a fixed-SF truth ratio as alt-efficiency / nominal-efficiency."""
    regime = source_regime(args)
    nom_samples = source_samples(args, regime, "nominal")
    alt_samples = source_samples(args, regime, "alt")
    if not nom_samples or not alt_samples:
        raise RuntimeError(
            f"Cannot compute truth SF for SF_{flavour} WP={wp} pT=[{bin_lo},{bin_hi}]: "
            f"missing {regime} nominal/alt source samples "
            f"(nominal={nom_samples}, alt={alt_samples})"
        )

    try:
        args_eff_nom = copy.copy(args)
        args_eff_nom.samples = ",".join(dedupe_preserve_order(nom_samples))
        args_eff_alt = copy.copy(args)
        args_eff_alt.samples = ",".join(dedupe_preserve_order(alt_samples))
        eff_nom_str, _ = effmc_utils.get_mc_eff_pt_sim(
            flavour, args_eff_nom, wp, bin_lo, bin_hi, zll_alt=False
        )
        eff_alt_str, _ = effmc_utils.get_mc_eff_pt_sim(
            flavour,
            args_eff_alt,
            wp,
            bin_lo,
            bin_hi,
            zll_alt=(regime in {"zll", "combined"}),
        )
        eff_nom = float(eff_nom_str)
        eff_alt = float(eff_alt_str)
        if eff_nom <= 0:
            raise ZeroDivisionError("Nominal efficiency is <= 0")
        ratio = eff_alt / eff_nom
        print(
            f"INFO: Truth SF for SF_{flavour} WP={wp} pT=[{bin_lo},{bin_hi}] "
            f"source={regime} nominal={','.join(nom_samples)} "
            f"alt={','.join(alt_samples)} ({TRUTH_REFERENCE_LABELS[regime]}): "
            f"eff_nom={eff_nom:.6f}, eff_alt={eff_alt:.6f}, ratio={ratio:.6f}"
        )
        return ratio
    except Exception as exc:
        raise RuntimeError(
            f"Failed to compute truth SF ratio for flavour='{flavour}', WP='{wp}', "
            f"pT=[{bin_lo},{bin_hi}] using {regime} sources "
            f"(nominal={nom_samples}, alt={alt_samples}): {exc}"
        ) from exc
