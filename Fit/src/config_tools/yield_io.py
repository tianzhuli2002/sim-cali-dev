"""Shared ROOT histogram readers for efficiency and yield calculations."""

from __future__ import annotations

import math

import config_tools.samples_utils as samples_utils
from config_tools.pt_intervals import select_root_axis_interval


_TOTAL_YIELD_RATIO_CACHE = {}


def pt_bin_indices_half_open(
    hist,
    bin_lo: int,
    bin_hi: int,
    *,
    include_overflow: bool = False,
):
    """Return strict ``[bin_lo, bin_hi)`` ROOT bins for a pT histogram."""
    selected = select_root_axis_interval(
        hist.GetXaxis(),
        bin_lo,
        bin_hi,
        include_overflow=include_overflow,
    )
    return selected.first_bin, selected.last_bin


def sample_with_run_tag(sample: str, args) -> str:
    run_tag = "run2" if getattr(args, "isRun2", False) else "run3"
    if sample.endswith("_run2") or sample.endswith("_run3"):
        return sample
    return f"{sample}_{run_tag}"


def truth_tokens_from_histofiles(args, flavour=None, sample_blocks=None):
    """Return MC sample tokens derived from generated SampleBlock HistoFiles."""
    if sample_blocks is None:
        sample_blocks = args.generated_sample_blocks
    if not sample_blocks:
        model = args.fit_model
        tokens = tuple(model.ttbar_sl.nominal_samples) + tuple(model.zll.nominal_samples)
        if not tokens:
            raise RuntimeError("No generated sample blocks or enabled nominal physics samples")
        return list(dict.fromkeys(tokens))

    flav_tag = None
    if flavour == "b":
        flav_tag = "_b_jets_"
    elif flavour == "c":
        flav_tag = "_c_jets_"
    elif flavour == "l":
        flav_tag = "_light_jets_"

    tokens = []
    for block in sample_blocks:
        # Truth calculations should only use MC composition, not pseudo-data.
        if str(block.get("Type", "")).upper() == "DATA":
            continue
        sample_name = str(block.get("Sample", ""))
        if flav_tag and flav_tag not in sample_name:
            continue
        histofiles = str(block.get("HistoFiles", ""))
        if not histofiles:
            continue
        for token in histofiles.split(","):
            token = token.strip()
            if token and token not in tokens:
                tokens.append(token)

    if tokens:
        return tokens

    raise RuntimeError(
        f"Generated sample blocks contain no MC HistoFiles for flavour={flavour!r}"
    )


def read_zll_total_yield_point_sample(args, sample_token, flavour, bin_lo, bin_hi):
    """Read one complete Zll flavour/pT yield from fitted intervals."""
    from config_tools import fit_yield_contract

    patterns = []
    for wp in [*(str(value) for value in args.working_points), "100"]:
        patterns.extend(
            fit_yield_contract.zll_interval_sample_patterns(
                args, flavour, wp, bin_lo, bin_hi
            )
        )
    records = fit_yield_contract.histogram_records_for_patterns(
        args,
        patterns,
        context=(
            f"Zll total yield flavour={flavour}, "
            f"pT=[{bin_lo},{bin_hi})"
        ),
    )
    sample_stem = sample_with_run_tag(sample_token, args)
    value, variance = fit_yield_contract.sum_histogram_records(
        args,
        sample_stem,
        records,
    )
    return value, math.sqrt(variance)


def total_zll_yield_ratio_point(args, flavour, bin_lo, bin_hi, sample_blocks=None):
    """Return truth for the complete attached Zll flavour block."""
    cache_key = (
        "total_zll_yield_ratio",
        getattr(args, "input_dir", ""),
        str(flavour),
        int(bin_lo),
        int(bin_hi),
    )
    if cache_key in _TOTAL_YIELD_RATIO_CACHE:
        return _TOTAL_YIELD_RATIO_CACHE[cache_key]

    tokens = truth_tokens_from_histofiles(args, flavour, sample_blocks=sample_blocks)
    nom_tokens = samples_utils.zll_truth_source_samples(
        args,
        tokens=tokens,
        alt=False,
        with_run_tag=False,
    )
    alt_tokens = samples_utils.zll_truth_source_samples(
        args,
        tokens=tokens,
        alt=True,
        with_run_tag=False,
    )

    # In LCali templates, MC HistoFiles are often nominal-only by design.
    # Use the explicitly configured alternative sample list when it is absent.
    if not alt_tokens:
        alt_tokens = samples_utils.zll_truth_source_samples(
            args,
            alt=True,
            with_run_tag=False,
        )

    if not nom_tokens or not alt_tokens:
        raise RuntimeError(
            f"Missing nominal or alternative Zll yield sources for flavour='{flavour}', "
            f"pT=[{bin_lo},{bin_hi}]: nominal={nom_tokens}, alternative={alt_tokens}"
        )
    nominal_points = [read_zll_total_yield_point_sample(args, token, flavour, bin_lo, bin_hi) for token in nom_tokens]
    alternative_points = [read_zll_total_yield_point_sample(args, token, flavour, bin_lo, bin_hi) for token in alt_tokens]
    total_nom = sum(value for value, _ in nominal_points)
    total_alt = sum(value for value, _ in alternative_points)
    nominal_error = math.sqrt(sum(error * error for _, error in nominal_points))
    alternative_error = math.sqrt(sum(error * error for _, error in alternative_points))
    if total_nom <= 0:
        raise ZeroDivisionError(
            f"Nominal Zll total <= 0 for flavour='{flavour}', pT=[{bin_lo},{bin_hi}]"
        )
    ratio = total_alt / total_nom
    ratio_error = math.sqrt((alternative_error / total_nom) ** 2 + (total_alt * nominal_error / total_nom ** 2) ** 2)
    if not all(math.isfinite(value) for value in (ratio, ratio_error, total_alt, total_nom)):
        raise RuntimeError(f"Non-finite Zll truth ratio/error for flavour='{flavour}', pT=[{bin_lo},{bin_hi})")
    print(
        f"INFO: Norm factor ratio for {flavour} pT=[{bin_lo},{bin_hi}]: "
        f"nom={total_nom:.1f}, alt={total_alt:.1f}, ratio={ratio:.6f} "
    )

    point = {
        "alternative_yield": total_alt,
        "alternative_error": alternative_error,
        "nominal_yield": total_nom,
        "nominal_error": nominal_error,
        "ratio": ratio,
        "ratio_error": ratio_error,
        "alternative_samples": alt_tokens,
        "nominal_samples": nom_tokens,
        "truth_definition": (
            "full attached Zll flavour block: "
            "sum(alternative) / sum(nominal)"
        ),
    }
    _TOTAL_YIELD_RATIO_CACHE[cache_key] = point
    return point
