"""Shared ROOT histogram readers for efficiency and yield calculations."""

from __future__ import annotations

import os

import config_tools.samples_utils as samples_utils
from config_tools import region_splits


_TOTAL_YIELD_RATIO_CACHE = {}


def _is_missing(hist) -> bool:
    return not hist or (hasattr(hist, "IsZombie") and hist.IsZombie())


def pt_bin_indices_half_open(hist, bin_lo: int, bin_hi: int):
    """Return ROOT bin indices implementing [bin_lo, bin_hi) on a pT axis."""
    nbins = int(hist.GetNbinsX())
    lo_idx = int(hist.FindBin(bin_lo))
    hi_idx = int(hist.FindBin(bin_hi)) - 1
    lo_idx = max(1, min(lo_idx, nbins))
    hi_idx = max(0, min(hi_idx, nbins))
    return lo_idx, hi_idx


def integral_half_open(hist, bin_lo: int, bin_hi: int) -> float:
    """Integrate histogram in [bin_lo, bin_hi), excluding under/overflow bins."""
    lo_idx, hi_idx = pt_bin_indices_half_open(hist, bin_lo, bin_hi)
    if hi_idx < lo_idx:
        return 0.0
    return float(hist.Integral(lo_idx, hi_idx))


def _zll_region_base(wp: str, flavour: str, passed: bool, tagger: str | None = "GN2v01") -> str:
    tagger = region_splits.normalize_zll_gn2_tagger(tagger)
    state = "pass" if passed else "fail"
    return f"Zll_basic_final_{tagger}_{state}PCBTWP{wp}_{flavour}"


def _legacy_zll_region_base(wp: str, flavour: str, passed: bool) -> str:
    state = "pass" if passed else "fail"
    return f"Zll_basic_final_{state}PCBTWP{wp}_{flavour}"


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
    if _is_missing(pass_hist) or _is_missing(fail_hist):
        legacy_pass_region = _legacy_zll_region_base(wp, flavour, True)
        legacy_fail_region = _legacy_zll_region_base(wp, flavour, False)
        legacy_pass_name = (
            f"pTSplits/{legacy_pass_region}/jet1_SV_mass_pt{bin_lo}to{bin_hi}_"
            f"{legacy_pass_region}"
        )
        legacy_fail_name = (
            f"pTSplits/{legacy_fail_region}/jet1_SV_mass_pt{bin_lo}to{bin_hi}_"
            f"{legacy_fail_region}"
        )
        pass_hist = in_file.Get(legacy_pass_name)
        fail_hist = in_file.Get(legacy_fail_name)
        if not _is_missing(pass_hist) and not _is_missing(fail_hist):
            return pass_hist, fail_hist

    if _is_missing(pass_hist):
        raise RuntimeError(f"Failed to retrieve pass histogram: {pass_name}")
    if _is_missing(fail_hist):
        raise RuntimeError(f"Failed to retrieve fail histogram: {fail_name}")
    return pass_hist, fail_hist


def get_zll_legacy_pass_fail_histos(in_file, wp: str, flavour: str, tagger: str | None = "GN2v01"):
    """Return legacy NOSYS Zll pass/fail pT histograms."""
    wp = str(wp)
    flavour = str(flavour)
    pass_dir = _zll_region_base(wp, flavour, True, tagger)
    fail_dir = _zll_region_base(wp, flavour, False, tagger)
    pass_name = f"NOSYS/{pass_dir}/jet1_pt_{pass_dir}"
    fail_name = f"NOSYS/{fail_dir}/jet1_pt_{fail_dir}"
    pass_hist = in_file.Get(pass_name)
    fail_hist = in_file.Get(fail_name)
    if _is_missing(pass_hist) or _is_missing(fail_hist):
        legacy_pass_dir = _legacy_zll_region_base(wp, flavour, True)
        legacy_fail_dir = _legacy_zll_region_base(wp, flavour, False)
        legacy_pass_name = f"NOSYS/{legacy_pass_dir}/jet1_pt_{legacy_pass_dir}"
        legacy_fail_name = f"NOSYS/{legacy_fail_dir}/jet1_pt_{legacy_fail_dir}"
        pass_hist = in_file.Get(legacy_pass_name)
        fail_hist = in_file.Get(legacy_fail_name)
        if not _is_missing(pass_hist) and not _is_missing(fail_hist):
            return pass_hist, fail_hist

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
    """Read Zll pass/fail yields from pTSplits, falling back to legacy pT histograms."""
    try:
        pass_hist, fail_hist = get_zll_ptsplits_pass_fail_histos(
            in_file, wp, flavour, bin_lo, bin_hi, tagger
        )
        return (
            float(pass_hist.Integral(0, pass_hist.GetNbinsX())),
            float(fail_hist.Integral(0, fail_hist.GetNbinsX())),
        )
    except RuntimeError:
        pass_hist, fail_hist = get_zll_legacy_pass_fail_histos(in_file, wp, flavour, tagger)
        return (
            integral_half_open(pass_hist, int(bin_lo), int(bin_hi)),
            integral_half_open(fail_hist, int(bin_lo), int(bin_hi)),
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
        sample_blocks = getattr(args, "_generated_sample_blocks", None)
    if not sample_blocks:
        samples_raw = getattr(args, "samples", "") or ""
        return [s.strip() for s in samples_raw.split(",") if s.strip()]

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

    samples_raw = getattr(args, "samples", "") or ""
    return [s.strip() for s in samples_raw.split(",") if s.strip()]


def read_zll_total_yield_sample(args, sample_token, flavour, bin_lo, bin_hi):
    """Read one Zll total-yield pT integral from nominal or all/ fallback files."""
    import ROOT as root

    sample_stem = sample_with_run_tag(sample_token, args)
    primary = f"{args.input_dir}/{sample_stem}.root"
    fallback = f"{args.input_dir}/all/{sample_stem}.root"
    file_handle = root.TFile.Open(primary, "READ")
    if (not file_handle or file_handle.IsZombie()) and os.path.isdir(f"{args.input_dir}/all"):
        file_handle = root.TFile.Open(fallback, "READ")
    if not file_handle or file_handle.IsZombie():
        return 0.0

    try:
        basic_dir = f"Zll_basic_final_{flavour}"
        basic_hist = f"jet1_pt_{basic_dir}"
        hist = file_handle.Get(f"NOSYS/{basic_dir}/{basic_hist}")
        if not hist:
            return 0.0
        return integral_half_open(hist, int(bin_lo), int(bin_hi))
    finally:
        file_handle.Close()


def total_zll_yield_ratio(args, flavour, bin_lo, bin_hi, zjets_only=True, sample_blocks=None):
    """Return alt/nominal total-yield ratio for one Zll flavour pT bin."""
    cache_key = (
        "total_zll_yield_ratio",
        getattr(args, "input_dir", ""),
        str(flavour),
        int(bin_lo),
        int(bin_hi),
        bool(zjets_only),
    )
    if cache_key in _TOTAL_YIELD_RATIO_CACHE:
        return _TOTAL_YIELD_RATIO_CACHE[cache_key]

    try:
        tokens = truth_tokens_from_histofiles(args, flavour, sample_blocks=sample_blocks)
        nom_tokens = samples_utils.zll_truth_source_samples(
            args,
            tokens=tokens,
            alt=False,
            zjets_only=zjets_only,
            with_run_tag=False,
        )
        alt_tokens = samples_utils.zll_truth_source_samples(
            args,
            tokens=tokens,
            alt=True,
            zjets_only=zjets_only,
            with_run_tag=False,
        )

        # In LCali templates, MC HistoFiles are often nominal-only by design.
        # If alt Z+jets is not present in HistoFiles, fall back to configured
        # sample list so truth-norm ratio still evaluates alt/nominal.
        if not alt_tokens:
            alt_tokens = samples_utils.zll_truth_source_samples(
                args,
                alt=True,
                zjets_only=zjets_only,
                with_run_tag=False,
            )

        total_nom = sum(
            read_zll_total_yield_sample(args, token, flavour, bin_lo, bin_hi)
            for token in nom_tokens
        )
        total_alt = sum(
            read_zll_total_yield_sample(args, token, flavour, bin_lo, bin_hi)
            for token in alt_tokens
        )

        if total_nom <= 0:
            raise ZeroDivisionError(f"Nominal total events <= 0 for flavor {flavour}")

        ratio = total_alt / total_nom
        print(
            f"INFO: Norm factor ratio for {flavour} pT=[{bin_lo},{bin_hi}]: "
            f"nom={total_nom:.1f}, alt={total_alt:.1f}, ratio={ratio:.6f} "
        )
    except Exception as exc:
        print(
            f"WARNING: failed to compute total yield ratio for flavour='{flavour}', "
            f"pT=[{bin_lo},{bin_hi}] ({exc}); falling back to 1.0"
        )
        ratio = 1.0

    _TOTAL_YIELD_RATIO_CACHE[cache_key] = ratio
    return ratio
