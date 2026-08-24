"""Shared ROOT histogram readers for efficiency and yield calculations."""

from __future__ import annotations

import ctypes
import math

import config_tools.samples_utils as samples_utils
from config_tools import region_splits
from config_tools import fit_paths
from config_tools.pt_intervals import select_root_axis_interval


_TOTAL_YIELD_RATIO_CACHE = {}


def _is_missing(hist) -> bool:
    return not hist or (hasattr(hist, "IsZombie") and hist.IsZombie())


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


def integral_half_open(
    hist,
    bin_lo: int,
    bin_hi: int,
    *,
    include_overflow: bool = False,
) -> float:
    """Integrate histogram in [bin_lo, bin_hi), excluding under/overflow bins."""
    lo_idx, hi_idx = pt_bin_indices_half_open(
        hist,
        bin_lo,
        bin_hi,
        include_overflow=include_overflow,
    )
    if hi_idx < lo_idx:
        return 0.0
    return float(hist.Integral(lo_idx, hi_idx))


def integral_observable_yield(hist) -> float:
    """Integrate observable underflow plus regular bins, excluding overflow.

    The SV-mass underflow is a physical no-reconstructed-SV category. Its
    overflow is outside the fitted observable range and is excluded.
    """
    return float(hist.Integral(0, hist.GetNbinsX()))


def _zll_region_base(wp: str, flavour: str, passed: bool, tagger: str | None = "GN2v01") -> str:
    tagger = region_splits.normalize_zll_gn2_tagger(tagger)
    state = "pass" if passed else "fail"
    return f"Zll_basic_final_{tagger}_{state}PCBTWP{wp}_{flavour}"


def get_zll_ptsplits_pass_fail_histos(
    in_file,
    wp: str,
    flavour: str,
    bin_lo: int,
    bin_hi: int,
    tagger: str | None = "GN2v01",
):
    """Return Zll pass/fail templates for one pT split bin."""
    wp = str(wp)
    flavour = str(flavour)
    pass_region = _zll_region_base(wp, flavour, True, tagger)
    fail_region = _zll_region_base(wp, flavour, False, tagger)
    pass_dir = f"pTSplits/{pass_region}"
    fail_dir = f"pTSplits/{fail_region}"
    pass_name = (
        f"{pass_dir}/jet1_SV_mass_pt{bin_lo}to{bin_hi}_"
        f"{pass_region}"
    )
    fail_name = (
        f"{fail_dir}/jet1_SV_mass_pt{bin_lo}to{bin_hi}_"
        f"{fail_region}"
    )

    pass_hist = in_file.Get(pass_name)
    fail_hist = in_file.Get(fail_name)
    if _is_missing(pass_hist):
        raise RuntimeError(f"Failed to retrieve pass histogram: {pass_name}")
    if _is_missing(fail_hist):
        raise RuntimeError(f"Failed to retrieve fail histogram: {fail_name}")
    return pass_hist, fail_hist


def get_zll_pass_fail_yields_from_file(
    in_file,
    wp: str,
    flavour: str,
    bin_lo: int,
    bin_hi: int,
    tagger: str | None = "GN2v01",
):
    """Read Zll pass/fail yields from the required production split templates."""
    pass_hist, fail_hist = get_zll_ptsplits_pass_fail_histos(
        in_file, wp, flavour, bin_lo, bin_hi, tagger
    )
    return (
        integral_observable_yield(pass_hist),
        integral_observable_yield(fail_hist),
    )


def integral_observable_yield_and_variance(hist):
    """Return fitted observable yield and Sumw2, including SV underflow."""
    error = ctypes.c_double(0.0)
    value = float(
        hist.IntegralAndError(
            0,
            hist.GetNbinsX(),
            error,
        )
    )
    variance = float(error.value) ** 2

    if (
        not math.isfinite(value)
        or not math.isfinite(variance)
        or variance < 0.0
    ):
        raise RuntimeError(
            "Invalid observable yield/variance: "
            f"value={value}, variance={variance}"
        )

    return value, variance


def get_ttbar_electron_ptsplits_pass_fail_histos(
    in_file,
    region_prefix: str,
    wp: str,
    flavour: str,
    bin_lo: int,
    bin_hi: int,
):
    """Return the exact selected electron templates used by the fit."""
    if "Electron" not in region_prefix:
        raise ValueError(
            f"Expected electron region prefix, got: {region_prefix}"
        )

    region_base = (
        "Electron"
        + region_prefix.split("Electron", 1)[-1]
    )

    pass_region = (
        f"{region_base}_passPCBTWP{wp}_{flavour}"
    )
    fail_region = (
        f"{region_base}_failPCBTWP{wp}_{flavour}"
    )

    pass_name = (
        f"pTSplits/{pass_region}/"
        f"jet_bLep_SV_mass_pt{bin_lo}to{bin_hi}_"
        f"{pass_region}"
    )
    fail_name = (
        f"pTSplits/{fail_region}/"
        f"jet_bLep_SV_mass_pt{bin_lo}to{bin_hi}_"
        f"{fail_region}"
    )

    pass_hist = in_file.Get(pass_name)
    fail_hist = in_file.Get(fail_name)

    source = (
        in_file.GetName()
        if hasattr(in_file, "GetName")
        else "<unknown>"
    )

    if _is_missing(pass_hist):
        raise RuntimeError(
            "Failed to retrieve electron fit pass histogram: "
            f"{pass_name} from {source}"
        )

    if _is_missing(fail_hist):
        raise RuntimeError(
            "Failed to retrieve electron fit fail histogram: "
            f"{fail_name} from {source}"
        )

    return pass_hist, fail_hist


def get_ttbar_electron_pass_fail_yields_from_file(
    in_file,
    region_prefix: str,
    wp: str,
    flavour: str,
    bin_lo: int,
    bin_hi: int,
):
    """Read electron yields from exact pT-split fit templates."""
    pass_hist, fail_hist = (
        get_ttbar_electron_ptsplits_pass_fail_histos(
            in_file,
            region_prefix,
            wp,
            flavour,
            bin_lo,
            bin_hi,
        )
    )

    pass_yield, pass_variance = (
        integral_observable_yield_and_variance(pass_hist)
    )
    fail_yield, fail_variance = (
        integral_observable_yield_and_variance(fail_hist)
    )

    return (
        pass_yield,
        fail_yield,
        pass_variance,
        fail_variance,
    )


def get_pass_fail_histos(region_prefix, in_file, args, wp, flavour):
    """Return ttbar/Zll pass and fail histograms for the canonical PCBT layout."""
    if "W1" in region_prefix:
        flavour = f"W1{flavour}"
    if "W2" in region_prefix:
        flavour = f"W2{flavour}"

    if "Electron" in region_prefix:
        region_dir = "Electron" + region_prefix.split("Electron", 1)[-1]
    elif "Muon" in region_prefix:
        region_dir = "Muon" + region_prefix.split("Muon", 1)[-1]
    elif "Zll" in region_prefix:
        region_dir = "Zll" + region_prefix.split("Zll", 1)[-1]
    else:
        raise ValueError(f"Unsupported region prefix: {region_prefix}")

    if "Electron" in region_prefix or "Muon" in region_prefix:
        pass_name = (
            f"NOSYS/{region_dir}_passPCBTWP{wp}_{flavour}/"
            f"jet_{region_prefix}_passPCBTWP{wp}_{flavour}"
        )
        fail_name = (
            f"NOSYS/{region_dir}_failPCBTWP{wp}_{flavour}/"
            f"jet_{region_prefix}_failPCBTWP{wp}_{flavour}"
        )
    else:
        pass_name = (
            f"NOSYS/{region_dir}_passPCBTWP{wp}_{flavour}/"
            f"jet1_{region_prefix}_passPCBTWP{wp}_{flavour}"
        )
        fail_name = (
            f"NOSYS/{region_dir}_failPCBTWP{wp}_{flavour}/"
            f"jet1_{region_prefix}_failPCBTWP{wp}_{flavour}"
        )

    if getattr(args, "debug_effmc", False):
        print(f"Getting histograms {pass_name} and {fail_name}")
        print(f"from file {in_file.GetName()}")
        print(f"for flavour {flavour} and WP {wp}")
        print(f"for region {region_prefix}")

    pass_hist = in_file.Get(pass_name)
    fail_hist = in_file.Get(fail_name)
    if _is_missing(pass_hist):
        raise RuntimeError(f"Failed to retrieve pass histogram: {pass_name}")
    if _is_missing(fail_hist):
        raise RuntimeError(f"Failed to retrieve fail histogram: {fail_name}")
    return pass_hist, fail_hist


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
    """Read one exact half-open Zll pT yield and its Sumw2 uncertainty."""
    import ROOT as root

    sample_stem = sample_with_run_tag(sample_token, args)
    input_dir = fit_paths.input_dir_for_args(args)
    primary = f"{input_dir}/{sample_stem}.root"
    file_handle = root.TFile.Open(primary, "READ")
    if not file_handle or file_handle.IsZombie():
        raise RuntimeError(
            f"Cannot open Zll yield source for sample '{sample_token}': '{primary}'"
        )

    try:
        basic_dir = f"Zll_basic_final_{flavour}"
        basic_hist = f"jet1_pt_{basic_dir}"
        hist = file_handle.Get(f"NOSYS/{basic_dir}/{basic_hist}")
        if not hist:
            raise RuntimeError(
                f"Missing Zll yield histogram 'NOSYS/{basic_dir}/{basic_hist}' "
                f"in '{file_handle.GetName()}'"
            )
        first, last = pt_bin_indices_half_open(hist, int(bin_lo), int(bin_hi))
        if last < first:
            return 0.0, 0.0
        error = ctypes.c_double(0.0)
        value = float(hist.IntegralAndError(first, last, error))
        if not math.isfinite(value) or not math.isfinite(error.value):
            raise RuntimeError(f"Non-finite Zll yield/error for sample='{sample_token}', flavour='{flavour}', pT=[{bin_lo},{bin_hi})")
        return value, float(error.value)
    finally:
        file_handle.Close()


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
