#!/usr/bin/env python3
"""Profiled SFl information screen for the fit-facing Zll raw-GN2 split."""

from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
import ROOT


CAMPAIGN = Path(__file__).resolve().parents[1]
OUTPUT = CAMPAIGN / "results" / "ZLL_SF65_PARTITION_SCAN.csv"
INPUT_ROOT = Path("/data/leet/FFTutorial/sim_cali_postprocess_16_10/splitByPt")
SAMPLES = {
    "nominal": "Zll_Z_jets_Sherpa",
    "alternative": "Zll_Z_jets_MadGraph",
    "backgrounds": (
        "Zll_VBS",
        "Zll_W_jets_Sherpa",
        "Zll_ttbar",
        "Zll_ZZ",
        "Zll_WZ",
        "Zll_single_top",
    ),
}
TAGGERS = ("GN2v01", "GN2Flip")
PT_BINS = ((20, 40), (40, 60), (60, 140), (140, 400))
FLAVOURS = ("b", "c", "l")
CHILDREN = (("low", "GN2lt3p5"), ("high", "GN2ge3p5"))
CHILD_TOKENS = {**dict(CHILDREN), "invalid": "GN2invalid3p5"}


def require_file(sample: str) -> Path:
    path = INPUT_ROOT / f"{sample}_run3.root"
    if not path.is_file() or path.is_symlink():
        raise RuntimeError(f"Required fit-facing source must be a regular file: {path}")
    return path


def open_source(sample: str):
    path = require_file(sample)
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open required ROOT source: {path}")
    return path, root_file


def hist_name(tagger: str, flavour: str | None, pt: tuple[int, int], child: str | None) -> str:
    directory = f"Zll_basic_final_{tagger}_passPCBTWP65"
    if child is not None:
        directory += "_pcbt65_raw_gn2"
    if flavour:
        directory += f"_{flavour}"
    interval = f"pt{pt[0]}to{pt[1]}"
    if child is None:
        key = f"jet1_SV_mass_{interval}_{directory}"
    else:
        token = CHILD_TOKENS[child]
        key = f"jet1_SV_mass_{interval}_{token}_pcbt65_raw_gn2_{directory}"
    return f"pTSplits/{directory}/{key}"


def get_hist(root_file, sample: str, tagger: str, flavour: str | None,
             pt: tuple[int, int], child: str | None):
    path = hist_name(tagger, flavour, pt, child)
    hist = root_file.Get(path)
    source = require_file(sample)
    context = f"file={source}, histogram={path}"
    if not hist:
        raise RuntimeError(f"Missing required ROOT histogram ({context})")
    if hist.ClassName() != "TH1D" or int(hist.GetDimension()) != 1:
        raise RuntimeError(
            f"Expected one-dimensional TH1D, got {hist.ClassName()} "
            f"dimension={hist.GetDimension()} ({context})"
        )
    values = np.asarray(
        [float(hist.GetBinContent(i)) for i in range(int(hist.GetNbinsX()) + 2)],
        dtype=float,
    )
    variances = np.asarray(
        [float(hist.GetBinError(i)) ** 2 for i in range(int(hist.GetNbinsX()) + 2)],
        dtype=float,
    )
    if not np.all(np.isfinite(values)) or not np.all(np.isfinite(variances)):
        raise RuntimeError(f"Non-finite contents or errors ({context})")
    if np.any(variances < 0):
        raise RuntimeError(f"Negative SumW2 ({context})")
    edges = np.asarray(
        [float(hist.GetXaxis().GetBinLowEdge(i)) for i in range(1, int(hist.GetNbinsX()) + 1)]
        + [float(hist.GetXaxis().GetBinUpEdge(int(hist.GetNbinsX())))],
        dtype=float,
    )
    return values, variances, edges


def get_optional_hist(root_file, sample: str, tagger: str, flavour: str | None,
                      pt: tuple[int, int], child: str):
    path = hist_name(tagger, flavour, pt, child)
    if not root_file.Get(path):
        return None
    return get_hist(root_file, sample, tagger, flavour, pt, child)


def close_enough(left: np.ndarray, right: np.ndarray) -> bool:
    return bool(np.allclose(left, right, rtol=1e-9, atol=1e-8))


def validate_axes(histograms, context: str) -> None:
    reference = histograms[0][2]
    for values, variances, edges in histograms[1:]:
        if not np.array_equal(reference, edges):
            raise RuntimeError(f"Incompatible mSV axes ({context})")


def validate_partition(root_file, sample: str, tagger: str, flavour: str | None,
                       pt: tuple[int, int]) -> None:
    parent = get_hist(root_file, sample, tagger, flavour, pt, None)
    children = [get_hist(root_file, sample, tagger, flavour, pt, child)
                for child, _ in CHILDREN]
    invalid = get_optional_hist(root_file, sample, tagger, flavour, pt, "invalid")
    all_hists = [parent, *children] + ([invalid] if invalid is not None else [])
    context = f"file={require_file(sample)}, tagger={tagger}, flavour={flavour}, pT={pt}"
    validate_axes(all_hists, context)
    child_sumw = sum((hist[0] for hist in all_hists[1:]), np.zeros_like(parent[0]))
    child_sumw2 = sum((hist[1] for hist in all_hists[1:]), np.zeros_like(parent[1]))
    if not close_enough(parent[0], child_sumw):
        delta = float(np.max(np.abs(parent[0] - child_sumw)))
        raise RuntimeError(f"Raw-GN2 child SumW does not close (max bin diff={delta:g}; {context})")
    if not close_enough(parent[1], child_sumw2):
        delta = float(np.max(np.abs(parent[1] - child_sumw2)))
        raise RuntimeError(f"Raw-GN2 child SumW2 does not close (max bin diff={delta:g}; {context})")
    if invalid is not None and (np.any(invalid[0] != 0) or np.any(invalid[1] != 0)):
        raise RuntimeError(f"Configured omitted invalid raw-GN2 child is non-zero ({context})")


def aggregate_hist(root_files, sample_names, tagger, flavour, pt, child):
    summed = None
    summed_variance = None
    edges = None
    for sample in sample_names:
        values, variances, current_edges = get_hist(
            root_files[sample], sample, tagger, flavour, pt, child
        )
        if edges is not None and not np.array_equal(edges, current_edges):
            raise RuntimeError(f"Incompatible mSV axes while adding {sample}, tagger={tagger}, pT={pt}")
        edges = current_edges
        summed = values.copy() if summed is None else summed + values
        summed_variance = variances.copy() if summed_variance is None else summed_variance + variances
    return summed, summed_variance, edges


def profiled_information(nominal_columns: np.ndarray, expected: np.ndarray):
    if nominal_columns.ndim != 2 or nominal_columns.shape[1] != 3:
        raise RuntimeError("Internal error: expected b/c/light derivative columns")
    if np.any(expected < 0):
        raise RuntimeError("Negative Asimov expectation encountered in Fisher screen")
    supported = expected > 0
    if np.any((~supported) & np.any(nominal_columns != 0, axis=1)):
        raise RuntimeError("Non-zero signal derivative has zero Asimov expectation")
    derivatives = nominal_columns[supported]
    weights = 1.0 / expected[supported]
    fisher = derivatives.T @ (weights[:, None] * derivatives)
    direct = float(fisher[2, 2])
    heavy = fisher[:2, :2]
    cross = fisher[:2, 2]
    eigenvalues = np.linalg.eigvalsh(heavy)
    tolerance = max(float(np.max(eigenvalues)) * 1e-12, 1e-14)
    if float(np.min(eigenvalues)) <= tolerance:
        heavy_inverse = np.linalg.pinv(heavy, rcond=1e-12)
        heavy_rank = int(np.linalg.matrix_rank(heavy, tol=tolerance))
    else:
        heavy_inverse = np.linalg.inv(heavy)
        heavy_rank = 2
    profiled = float(direct - cross.T @ heavy_inverse @ cross)
    if profiled < -max(abs(direct) * 1e-9, 1e-12):
        raise RuntimeError(f"Negative profiled Fisher information: {profiled:g}")
    profiled = max(profiled, 0.0)
    return fisher, direct, profiled, heavy_rank


def screen_for(tagger, pt, state, root_files):
    children = (None,) if state == "inclusive" else tuple(child for child, _ in CHILDREN)
    nominal_cols = []
    expected_parts = []
    mcstat_parts = []
    for child in children:
        flav_hists = [
            get_hist(root_files[SAMPLES["nominal"]], SAMPLES["nominal"], tagger, flavour, pt, child)
            for flavour in FLAVOURS
        ]
        validate_axes(flav_hists, f"nominal flavour columns, {tagger}, pT={pt}, child={child}")
        nominal_cols.append(np.column_stack([hist[0][1:-1] for hist in flav_hists]))
        alt_total = get_hist(root_files[SAMPLES["alternative"]], SAMPLES["alternative"], tagger,
                             None, pt, child)
        bg_total = aggregate_hist(
            root_files, SAMPLES["backgrounds"], tagger, None, pt, child
        )
        if not np.array_equal(alt_total[2], bg_total[2]):
            raise RuntimeError(f"Alternative/background mSV axes differ ({tagger}, pT={pt}, child={child})")
        expected_parts.append((alt_total[0][1:-1] + bg_total[0][1:-1]))
        mcstat_parts.append((alt_total[1][1:-1] + bg_total[1][1:-1]))
    derivatives = np.concatenate(nominal_cols, axis=0)
    expected = np.concatenate(expected_parts)
    mcstat = np.concatenate(mcstat_parts)
    fisher, direct, profiled, heavy_rank = profiled_information(derivatives, expected)
    return {
        "n_fit_bins": int(len(expected)),
        "n_positive_expectation_bins": int(np.count_nonzero(expected > 0)),
        "expected_sumw": float(np.sum(expected)),
        "expected_sumw2": float(np.sum(mcstat)),
        "I_light_fixed_bc": direct,
        "I_light_profiled_bc": profiled,
        "sigma_light_fixed_bc": math.inf if direct == 0 else 1.0 / math.sqrt(direct),
        "sigma_light_profiled_bc": math.inf if profiled == 0 else 1.0 / math.sqrt(profiled),
        "profile_retention": math.nan if direct == 0 else profiled / direct,
        "heavy_fisher_rank": heavy_rank,
        "corr_b_c": float(fisher[0, 1] / math.sqrt(fisher[0, 0] * fisher[1, 1]))
        if fisher[0, 0] > 0 and fisher[1, 1] > 0 else math.nan,
    }


def main() -> None:
    root_files = {}
    source_paths = {}
    try:
        all_samples = (SAMPLES["nominal"], SAMPLES["alternative"], *SAMPLES["backgrounds"])
        for sample in all_samples:
            source_paths[sample], root_files[sample] = open_source(sample)

        rows = []
        for tagger in TAGGERS:
            for pt in PT_BINS:
                for sample in all_samples:
                    flavours = FLAVOURS if sample == SAMPLES["nominal"] else (None,)
                    for flavour in flavours:
                        validate_partition(root_files[sample], sample, tagger, flavour, pt)
                inclusive = screen_for(tagger, pt, "inclusive", root_files)
                split = screen_for(tagger, pt, "raw_split", root_files)
                rows.append({
                    "tagger": tagger,
                    "pt_low": pt[0],
                    "pt_high": pt[1],
                    "partition": "inclusive",
                    **inclusive,
                    "information_gain_vs_inclusive": 1.0,
                    "sigma_ratio_vs_inclusive": 1.0,
                })
                rows.append({
                    "tagger": tagger,
                    "pt_low": pt[0],
                    "pt_high": pt[1],
                    "partition": "raw_gn2_lt_ge_3p5",
                    **split,
                    "information_gain_vs_inclusive": (
                        split["I_light_profiled_bc"] / inclusive["I_light_profiled_bc"]
                        if inclusive["I_light_profiled_bc"] > 0 else math.nan
                    ),
                    "sigma_ratio_vs_inclusive": (
                        split["sigma_light_profiled_bc"] / inclusive["sigma_light_profiled_bc"]
                        if math.isfinite(inclusive["sigma_light_profiled_bc"])
                        and inclusive["sigma_light_profiled_bc"] > 0
                        else math.nan
                    ),
                })

        output_fields = [
            "tagger", "pt_low", "pt_high", "partition", "n_fit_bins",
            "n_positive_expectation_bins", "expected_sumw", "expected_sumw2",
            "I_light_fixed_bc", "I_light_profiled_bc", "sigma_light_fixed_bc",
            "sigma_light_profiled_bc", "profile_retention", "heavy_fisher_rank",
            "corr_b_c", "information_gain_vs_inclusive", "sigma_ratio_vs_inclusive",
            "asimov_source", "nominal_source", "alternative_source", "background_sources",
            "metric_note",
        ]
        OUTPUT.parent.mkdir(parents=True, exist_ok=True)
        with OUTPUT.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=output_fields)
            writer.writeheader()
            for row in rows:
                writer.writerow({
                    **row,
                    "asimov_source": "MadGraph alternative + nominal backgrounds",
                    "nominal_source": str(source_paths[SAMPLES["nominal"]]),
                    "alternative_source": str(source_paths[SAMPLES["alternative"]]),
                    "background_sources": ";".join(
                        str(source_paths[sample]) for sample in SAMPLES["backgrounds"]
                    ),
                    "metric_note": (
                        "Poisson Fisher screen from mSV bins; b/c profiled per common-pT cell; "
                        "raw-GN2 only, no CvsLight cross-partition or shared-jet covariance"
                    ),
                })
        print(f"Wrote {OUTPUT} ({len(rows)} rows; {len(all_samples)} exact sources validated)")
    finally:
        for root_file in root_files.values():
            root_file.Close()


if __name__ == "__main__":
    main()
