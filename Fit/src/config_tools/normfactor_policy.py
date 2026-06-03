"""NormFactor policy helpers shared by config generation code."""

from __future__ import annotations

import os
import re

import config_tools.samples_utils as samples_utils


def dedupe_preserve_order(items):
    return list(dict.fromkeys(items))


def charm_constraint_tau(args, flavour: str, policy: str, existing_tau):
    """Return the b-enhanced charm constraint tau from canonical policy syntax."""
    if existing_tau is not None:
        return existing_tau
    return None


def safe_sparse_ratio(num: float, den: float, context: str) -> float:
    """Return num/den, using unit fallback only for explicit sparse zero denominators."""
    if den <= 0.0:
        print(f"WARNING: denominator <= 0 for {context}; using sparse-bin fallback 1.0")
        return 1.0
    return num / den


def ttbar_source_samples_for_norm(args, source_kind: str) -> list[str]:
    return [
        sample
        for sample in samples_utils.resolve_yield_source_samples(
            args, "ttbar_sl", source_kind=source_kind, with_run_tag=True
        )
        if sample
    ]


def _root_file_integral(args, sample_stem: str, hist_path: str) -> float:
    import ROOT as root

    candidate_dirs = [args.input_dir]
    parent_dir = os.path.dirname(args.input_dir.rstrip("/"))
    if hist_path.startswith("pTSplits/"):
        candidate_dirs.append(os.path.join(parent_dir, "splitByPt"))
    candidate_dirs.append(os.path.join(args.input_dir, "all"))
    candidate_dirs.append(os.path.join(parent_dir, "all"))

    checked_paths = []
    for directory in dedupe_preserve_order(candidate_dirs):
        path = f"{directory}/{sample_stem}.root"
        checked_paths.append(path)
        root_file = root.TFile.Open(path, "READ")
        if not root_file or root_file.IsZombie():
            continue
        hist = root_file.Get(hist_path) or root_file.Get(f"NOSYS/{hist_path}")
        if hist:
            value = float(hist.Integral(0, hist.GetNbinsX()))
            root_file.Close()
            return value
        root_file.Close()

    raise RuntimeError(
        f"Missing histogram '{hist_path}' for '{sample_stem}.root' in "
        f"candidate files: {', '.join(checked_paths)}"
    )


def _sum_ttbar_histograms(args, source_kind: str, hist_paths: list[str]) -> float:
    total = 0.0
    for sample in ttbar_source_samples_for_norm(args, source_kind):
        sample_stem = sample[:-5] if sample.endswith(".root") else sample
        for hist_path in hist_paths:
            total += _root_file_integral(args, sample_stem, hist_path)
    return total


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
    for wp1 in args.working_points["wp"]:
        for wp2 in args.working_points["wp"]:
            paths.append(
                f"pTSplits/Muon_basic_final_{reco}_B_PCBTWP{wp1}_PCBTWP{wp2}_{combo}/"
                f"jet_bLep_SV_mass_ptW1_{pt1[0]}to{pt1[1]}_ptW2_{pt2[0]}to{pt2[1]}_"
                f"Muon_basic_final_{reco}_B_PCBTWP{wp1}_PCBTWP{wp2}_{combo}"
            )
    return paths


def ttbar_norm_truth_value(args, norm_name: str) -> float:
    """Return pseudo-data/nominal yield ratio for native ttbar SL norm blocks."""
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

    numerator = _sum_ttbar_histograms(args, "alt", hist_paths)
    denominator = _sum_ttbar_histograms(args, "nominal", hist_paths)
    ratio = safe_sparse_ratio(
        numerator,
        denominator,
        f"{norm_name} truth ratio (ttbar alt/nominal source)",
    )
    print(
        f"INFO: ttbar NormFactor truth ratio {norm_name}: "
        f"alt={numerator:.6g}, nominal={denominator:.6g}, ratio={ratio:.6g}"
    )
    return ratio
