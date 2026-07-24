"""NormFactor policy helpers shared by config generation code."""

from __future__ import annotations

import math
import re

import config_tools.samples_utils as samples_utils
from config_tools import fit_paths


def dedupe_preserve_order(items):
    return list(dict.fromkeys(items))


def charm_constraint_tau(args, flavour: str, policy: str, existing_tau):
    """Return the b-enhanced charm constraint tau from canonical policy syntax."""
    if existing_tau is not None:
        return existing_tau
    return None


def safe_sparse_ratio(num: float, den: float, context: str) -> float:
    """Return a finite physics ratio or fail with the complete quantity context."""
    if not all(map(math.isfinite, (num, den))):
        raise ValueError(f"Non-finite numerator or denominator for {context}: num={num}, den={den}")
    if den <= 0.0:
        raise ZeroDivisionError(f"Invalid denominator for {context}: num={num}, den={den}")
    return num / den


def ttbar_source_samples_for_norm(args, source_kind: str) -> list[str]:
    return [
        sample
        for sample in samples_utils.resolve_yield_source_samples(
            args, "ttbar_sl", source_kind=source_kind, with_run_tag=True
        )
        if sample
    ]


def _root_file_integral(args, sample_stem: str, hist_path: str) -> tuple[float, float]:
    import ROOT as root

    directory = (
        fit_paths.split_dir_for_args(args)
        if hist_path.startswith("pTSplits/")
        else fit_paths.input_dir_for_args(args)
    )
    path = f"{directory}/{sample_stem}.root"
    root_file = root.TFile.Open(path, "READ")
    if not root_file or root_file.IsZombie():
        raise FileNotFoundError(
            f"Configured ROOT file is missing or unreadable for sample={sample_stem}: {path}"
        )
    hist = root_file.Get(hist_path)
    if not hist:
        root_file.Close()
        raise RuntimeError(
            f"Missing histogram for sample={sample_stem}, ROOT file={path}, path={hist_path}"
        )
    error = root.Double(0.0)
    value = float(hist.IntegralAndError(0, hist.GetNbinsX(), error))
    error = float(error)
    root_file.Close()
    if not math.isfinite(value) or not math.isfinite(error):
        raise RuntimeError(
            f"Non-finite histogram integral/error for sample={sample_stem}, ROOT file={path}, path={hist_path}"
        )
    return value, error


def _sum_ttbar_histograms(args, source_kind: str, hist_paths: list[str]) -> tuple[float, float, list[str]]:
    total = 0.0
    variance = 0.0
    samples = ttbar_source_samples_for_norm(args, source_kind)
    if not samples:
        raise RuntimeError(f"No {source_kind} ttbar source samples resolved")
    for sample in samples:
        sample_stem = sample[:-5] if sample.endswith(".root") else sample
        for hist_path in hist_paths:
            value, error = _root_file_integral(args, sample_stem, hist_path)
            total += value
            variance += error * error
    if not math.isfinite(total) or not math.isfinite(variance):
        raise RuntimeError(f"Non-finite summed {source_kind} ttbar yield")
    return total, math.sqrt(variance), samples


def blep_norm_truth_hist_paths(args, flavour: str, bin_lo: int, bin_hi: int) -> list[str]:
    reco = args.reco_alg
    paths = [
        (
            f"pTSplits/Electron_basic_final_{reco}_B_passPCBTWP{wp}_{flavour}/"
            f"jet_bLep_SV_mass_pt{bin_lo}to{bin_hi}_Electron_basic_final_{reco}_B_passPCBTWP{wp}_{flavour}"
        )
        for wp in args.working_points["wp"]
    ]
    paths.append(
        f"pTSplits/Electron_basic_final_{reco}_B_passPCBTWP100_{flavour}/"
        f"jet_bLep_SV_mass_pt{bin_lo}to{bin_hi}_Electron_basic_final_{reco}_B_passPCBTWP100_{flavour}"
    )
    return paths


def w_norm_truth_hist_paths(args, combo: str, pt1: tuple[int, int], pt2: tuple[int, int]) -> list[str]:
    reco = args.reco_alg
    paths = []
    # The CL renderer includes the untagged PCBT100 state in addition to the
    # configured tagged WPs.  It is part of a Norm_W sample attachment and
    # must therefore also enter the closure truth yield.
    wps = [str(wp) for wp in args.working_points["wp"]] + ["100"]
    for wp1 in wps:
        for wp2 in wps:
            paths.append(
                f"pTSplits/Muon_basic_final_{reco}_B_PCBTWP{wp1}_PCBTWP{wp2}_{combo}/"
                f"jet_bLep_SV_mass_ptW1_{pt1[0]}to{pt1[1]}_ptW2_{pt2[0]}to{pt2[1]}_"
                f"Muon_basic_final_{reco}_B_PCBTWP{wp1}_PCBTWP{wp2}_{combo}"
            )
    return paths


def ttbar_norm_truth_point(args, norm_name: str) -> dict:
    """Return the exact alternative/nominal MC truth point for a ttbar NF.

    Yield errors are summed in quadrature from the ROOT ``Sumw2`` errors.
    Nominal and alternative source sets must be disjoint for the independent
    MC-statistical ratio propagation used here.
    """
    if norm_name.startswith("Norm_bLep_"):
        match = re.fullmatch(r"Norm_bLep_([bcl])_(\d+)_(\d+)", norm_name)
        if not match:
            raise ValueError(f"Unsupported Norm_bLep name '{norm_name}'")
        flavour, lo, hi = match.group(1), int(match.group(2)), int(match.group(3))
        hist_paths = blep_norm_truth_hist_paths(args, flavour, lo, hi)
    elif norm_name.startswith("Norm_W_"):
        match = re.fullmatch(r"Norm_W_([bcl]{2}|lcl)_(\d+)_(\d+)_(\d+)_(\d+)", norm_name)
        if not match:
            raise ValueError(f"Unsupported Norm_W name '{norm_name}'")
        combo = match.group(1)
        pt1 = (int(match.group(2)), int(match.group(3)))
        pt2 = (int(match.group(4)), int(match.group(5)))
        if combo == "lcl":
            pt1_label = f"{pt1[0]}_{pt1[1]}"
            pt2_label = f"{pt2[0]}_{pt2[1]}"
            combos = [
                item
                for item in ("ll", "lc", "cl")
                if item not in getattr(args, "exclude_w_probe_norms", [])
                and (item, pt1_label, pt2_label) not in getattr(args, "exclude_w_probe_norm_bins", set())
            ]
            hist_paths = [
                path
                for item in combos
                for path in w_norm_truth_hist_paths(args, item, pt1, pt2)
            ]
        else:
            hist_paths = w_norm_truth_hist_paths(args, combo, pt1, pt2)
    else:
        raise ValueError(f"Unsupported ttbar NormFactor name '{norm_name}'")

    numerator, numerator_error, alternative_samples = _sum_ttbar_histograms(args, "alt", hist_paths)
    denominator, denominator_error, nominal_samples = _sum_ttbar_histograms(args, "nominal", hist_paths)
    overlap = set(alternative_samples) & set(nominal_samples)
    if overlap:
        raise RuntimeError(
            f"Alternative and nominal ttbar source samples overlap for {norm_name}: {sorted(overlap)}"
        )
    ratio = safe_sparse_ratio(
        numerator,
        denominator,
        f"{norm_name} truth ratio (ttbar alt/nominal source)",
    )
    ratio_error = math.sqrt(
        (numerator_error / denominator) ** 2
        + (numerator * denominator_error / (denominator * denominator)) ** 2
    )
    if not math.isfinite(ratio_error):
        raise RuntimeError(f"Non-finite truth ratio uncertainty for {norm_name}")
    return {
        "alternative_yield": numerator,
        "alternative_error": numerator_error,
        "nominal_yield": denominator,
        "nominal_error": denominator_error,
        "ratio": ratio,
        "ratio_error": ratio_error,
        "histogram_paths": hist_paths,
        "alternative_samples": alternative_samples,
        "nominal_samples": nominal_samples,
    }


def ttbar_norm_truth_value(args, norm_name: str) -> float:
    """Compatibility convenience wrapper returning only the truth ratio."""
    point = ttbar_norm_truth_point(args, norm_name)
    print(
        f"INFO: ttbar NormFactor truth ratio {norm_name}: "
        f"alt={point['alternative_yield']:.6g}, nominal={point['nominal_yield']:.6g}, "
        f"ratio={point['ratio']:.6g}"
    )
    return point["ratio"]
