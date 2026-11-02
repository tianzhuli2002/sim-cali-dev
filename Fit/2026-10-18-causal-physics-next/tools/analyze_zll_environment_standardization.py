#!/usr/bin/env python3
"""Project and standardise Zll pT(Z)/Njets environments from 9D sparse inputs.

Only the normal GN2v01 PCBT/CvsLight fit regions are changed. Reweighting is
performed inside each common probe-pT bin, exclusive PCBT rank, CvsLight child,
fit flavour, campaign, and event-weight sign. Each step preserves the source
SumW separately for positive and negative weights. The first step matches
pT(Z); the second matches Njets conditional on pT(Z).
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path

import numpy as np
import ROOT


CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
RESULTS = CAMPAIGN_DIR / "results"
DEFAULT_INPUT_DIR = Path(
    "/data/leet/FFTutorial/zll_causal_environment_joint_2026_10_18/histograms"
)
CAMPAIGNS = (("mc23a", "2022"), ("mc23d", "2023"), ("mc23e", "2024"))
GENERATORS = ("Sherpa", "MadGraph", "Powheg")
ALT_GENERATORS = ("MadGraph", "Powheg")
JOBS_PER_GENERATOR = {"Sherpa": 80, "MadGraph": 15, "Powheg": 30}
SAMPLE_PARTS = {
    "Sherpa": "Sherpa",
    "MadGraph": "MadGraph",
    "Powheg": "Powheg_Pythia",
}
PARENT_REGION = "ZllCalibrationGN2NominalPtTruth"
COUNT_REGION = "ZllCalibrationGN2NominalPtTruthWeightCounts"
SPARSE_VARIABLES = (
    "jet1_SV_mass",
    "jet1_pt",
    "jet_Zll_probe_GN2_pcbt_rank",
    "jet_Zll_probe_GN2_c_vs_light",
    "jet_Zll_probe_GN2_probability_status",
    "jet_Zll_probe_fit_flavour",
    "zll_env_zpt",
    "zll_env_njets",
    "zll_env_weight_sign",
)
WEIGHTED_PATH = (
    f"NOSYS/{PARENT_REGION}/hist_nd_"
    + "_vs_".join(SPARSE_VARIABLES)
    + f"_{PARENT_REGION}"
)
COUNTS_PATH = (
    f"NOSYS/{COUNT_REGION}/hist_nd_"
    + "_vs_".join(SPARSE_VARIABLES)
    + f"_{COUNT_REGION}"
)

PT_BINS = ((20, 40), (40, 60), (60, 140), (140, 400))
WPS = (("100", 1), ("90", 2), ("85", 3), ("77", 4), ("70", 5))
FLAVOURS = ("l", "c", "b")
CHILDREN = ("C_low_t0p90", "C_high_t0p90")
ZPT_LABELS = ("50-100", "100-150", "150-200", "200+")
NJET_LABELS = ("0", "1", "2", "3", "4", "5+")
SIGN_LABELS = ("negative", "zero", "positive")

CHILD_SHAPE = (4, 5, 3, 2, 27, 4, 6, 3)
PARENT_SHAPE = (4, 5, 3, 27)
CHILD_SIZE = math.prod(CHILD_SHAPE)
PARENT_SIZE = math.prod(PARENT_SHAPE)
METRIC_COUNT = 12

sys.path.insert(0, str(CAMPAIGN_DIR / "tools"))
import analyze_zll_causal_oracles as causal  # noqa: E402


def declare_sparse_aggregator() -> None:
    code = r"""
    #include <THnSparse.h>
    #include <vector>

    namespace zll_environment_standardization {
    constexpr int kChildSize = 4 * 5 * 3 * 2 * 27 * 4 * 6 * 3;
    constexpr int kParentSize = 4 * 5 * 3 * 27;
    constexpr int kMetricCount = 12;

    std::vector<double> aggregate(THnSparse* histogram) {
      std::vector<double> out(
          2 * kChildSize + 2 * kParentSize + kMetricCount, 0.0);
      const int metricOffset = 2 * kChildSize + 2 * kParentSize;
      int coordinate[16] = {0};

      for (Long64_t i = 0; i < histogram->GetNbins(); ++i) {
        const double sumw = histogram->GetBinContent(i, coordinate);
        const double sumw2 = histogram->GetBinError2(i);
        out[metricOffset + 10] += sumw;
        out[metricOffset + 11] += sumw2;

        const int ptBin = coordinate[1];
        int pt = -1;
        if (ptBin >= 1 && ptBin <= 4) pt = 0;
        else if (ptBin >= 5 && ptBin <= 8) pt = 1;
        else if (ptBin >= 9 && ptBin <= 24) pt = 2;
        else if (ptBin >= 25 && ptBin <= 76) pt = 3;

        const int rank = coordinate[2];
        const int flavour = coordinate[5] - 1;
        const int mass = coordinate[0];
        if (pt < 0 || rank < 1 || rank > 5 ||
            flavour < 0 || flavour > 2 || mass < 0 || mass > 26) {
          continue;
        }

        const int rankIndex = rank - 1;
        const int parentIndex =
            (((pt * 5 + rankIndex) * 3 + flavour) * 27 + mass);
        out[2 * kChildSize + parentIndex] += sumw;
        out[2 * kChildSize + kParentSize + parentIndex] += sumw2;

        const int status = coordinate[4];
        const int score = coordinate[3];
        if (status != 1) {
          out[metricOffset] += sumw;
          out[metricOffset + 1] += sumw2;
          continue;
        }
        if (score == 0) {
          out[metricOffset + 2] += sumw;
          out[metricOffset + 3] += sumw2;
          continue;
        }

        int child = -1;
        if (score >= 1 && score <= 45) child = 0;
        else if (score >= 46 && score <= 51) child = 1;
        if (child < 0) continue;

        const int zptBin = coordinate[6];
        int zpt = -1;
        if (zptBin >= 11 && zptBin <= 20) zpt = 0;
        else if (zptBin >= 21 && zptBin <= 30) zpt = 1;
        else if (zptBin >= 31 && zptBin <= 40) zpt = 2;
        else if (zptBin >= 41 && zptBin <= 101) zpt = 3;
        if (zpt < 0) {
          out[metricOffset + 4] += sumw;
          out[metricOffset + 5] += sumw2;
          continue;
        }

        const int njetBin = coordinate[7];
        int njet = -1;
        if (njetBin == 1) njet = 0;
        else if (njetBin == 2) njet = 1;
        else if (njetBin == 3) njet = 2;
        else if (njetBin == 4) njet = 3;
        else if (njetBin == 5) njet = 4;
        else if (njetBin >= 6 && njetBin <= 13) njet = 5;
        if (njet < 0) {
          out[metricOffset + 6] += sumw;
          out[metricOffset + 7] += sumw2;
          continue;
        }

        const int sign = coordinate[8] - 1;
        if (sign < 0 || sign > 2) {
          out[metricOffset + 8] += sumw;
          out[metricOffset + 9] += sumw2;
          continue;
        }

        const int childIndex =
            (((((((pt * 5 + rankIndex) * 3 + flavour) * 2 + child) * 27
                + mass) * 4 + zpt) * 6 + njet) * 3 + sign);
        out[childIndex] += sumw;
        out[kChildSize + childIndex] += sumw2;
      }
      return out;
    }
    }
    """
    if not ROOT.gInterpreter.Declare(code):
        raise RuntimeError("Could not compile the THnSparse aggregation helper")


def expected_mass_edges() -> list[float]:
    return [-1000.0, 0.0, *[250.0 * i for i in range(1, 25)]]


def check_sparse_axes(histogram, context: str) -> None:
    if not histogram or not histogram.InheritsFrom("THnSparse"):
        raise TypeError(f"Expected THnSparse in {context}: {histogram}")
    if int(histogram.GetNdimensions()) != 9:
        raise RuntimeError(
            f"Wrong THnSparse dimension in {context}: {histogram.GetNdimensions()}"
        )
    axes = [histogram.GetAxis(i) for i in range(9)]
    expected = (
        (25, -1000.0, 6000.0),
        (96, 20.0, 500.0),
        (6, 0.5, 6.5),
        (50, 0.0, 1.0),
        (6, -0.5, 5.5),
        (3, -0.5, 2.5),
        (100, 0.0, 500.0),
        (12, 0.0, 12.0),
        (3, -1.5, 1.5),
    )
    for index, (axis, (bins, low, high)) in enumerate(zip(axes, expected, strict=True)):
        observed = (int(axis.GetNbins()), float(axis.GetXmin()), float(axis.GetXmax()))
        if observed[0] != bins or not math.isclose(observed[1], low, abs_tol=1e-12) or not math.isclose(
            observed[2], high, abs_tol=1e-12
        ):
            raise RuntimeError(f"Unexpected axis {index} in {context}: {observed}")
    observed_edges = [float(axes[0].GetBinLowEdge(i)) for i in range(1, 27)]
    if not np.allclose(observed_edges, expected_mass_edges(), rtol=0.0, atol=1e-10):
        raise RuntimeError(f"Unexpected mSV edges in {context}: {observed_edges}")
    if not math.isclose(float(axes[3].GetBinLowEdge(46)), 0.9, abs_tol=1e-10):
        raise RuntimeError(f"CvsLight threshold 0.90 is not an exact edge in {context}")
    for edge in (50.0, 100.0, 150.0, 200.0):
        bin_number = int(axes[6].FindFixBin(edge))
        if not math.isclose(float(axes[6].GetBinLowEdge(bin_number)), edge, abs_tol=1e-10):
            raise RuntimeError(f"pT(Z) edge {edge} is not exact in {context}")


def unpack_sparse(histogram, context: str) -> dict[str, np.ndarray]:
    check_sparse_axes(histogram, context)
    vector = ROOT.zll_environment_standardization.aggregate(histogram)
    raw = np.fromiter(
        vector,
        dtype=np.float64,
        count=2 * CHILD_SIZE + 2 * PARENT_SIZE + METRIC_COUNT,
    )
    if np.any(~np.isfinite(raw)):
        raise RuntimeError(f"Non-finite sparse aggregate in {context}")
    return {
        "child_sumw": raw[:CHILD_SIZE].reshape(CHILD_SHAPE),
        "child_sumw2": raw[CHILD_SIZE:2 * CHILD_SIZE].reshape(CHILD_SHAPE),
        "parent_sumw": raw[2 * CHILD_SIZE:2 * CHILD_SIZE + PARENT_SIZE].reshape(PARENT_SHAPE),
        "parent_sumw2": raw[
            2 * CHILD_SIZE + PARENT_SIZE:2 * CHILD_SIZE + 2 * PARENT_SIZE
        ].reshape(PARENT_SHAPE),
        "metrics": raw[-METRIC_COUNT:],
        "entries": float(histogram.GetEntries()),
        "occupied_bins": int(histogram.GetNbins()),
        "class_name": str(histogram.ClassName()),
    }


def expected_shards(input_dir: Path, generator: str, year: str) -> list[Path]:
    sample = f"Zll_Z_jets_{SAMPLE_PARTS[generator]}_{year}"
    jobs = JOBS_PER_GENERATOR[generator]
    return [
        input_dir / f"{sample}_Njobs_{jobs}_jobIndex_{index}.root"
        for index in range(jobs)
    ]


def validate_shard_inventory(input_dir: Path) -> dict[tuple[str, str], list[Path]]:
    if not input_dir.is_dir():
        raise FileNotFoundError(f"Missing exact shard input directory: {input_dir}")
    shards_by_source = {}
    expected = []
    for campaign, year in CAMPAIGNS:
        for generator in GENERATORS:
            shards = expected_shards(input_dir, generator, year)
            shards_by_source[(generator, campaign)] = shards
            expected.extend(shards)
    missing = [path for path in expected if not path.is_file()]
    if missing:
        raise FileNotFoundError(
            f"Missing {len(missing)} of {len(expected)} exact shard inputs; "
            f"first missing: {[str(path) for path in missing[:10]]}"
        )
    expected_names = {path.name for path in expected}
    observed_names = {
        path.name
        for path in input_dir.iterdir()
        if path.is_file() and path.suffix == ".root"
    }
    if observed_names != expected_names:
        raise RuntimeError(
            "Shard inventory differs from the submitted 375 jobs: "
            f"missing={sorted(expected_names - observed_names)[:10]}, "
            f"extra={sorted(observed_names - expected_names)[:10]}"
        )
    return shards_by_source


def sum_packed(target: dict | None, source: dict) -> dict:
    if target is None:
        return {
            name: value.copy() if isinstance(value, np.ndarray) else value
            for name, value in source.items()
        }
    for name in ("child_sumw", "child_sumw2", "parent_sumw", "parent_sumw2", "metrics"):
        target[name] += source[name]
    target["entries"] += source["entries"]
    target["occupied_bins"] += source["occupied_bins"]
    return target


def load_campaign_shards(
    shards: list[Path], generator: str, campaign: str
) -> tuple[dict, dict, dict]:
    weighted_total = None
    counts_total = None
    class_names = {}
    for index, path in enumerate(shards):
        if index % 20 == 0 or index + 1 == len(shards):
            print(
                f"Reading {generator}/{campaign}: shard {index + 1}/{len(shards)}.",
                flush=True,
            )
        root_file = ROOT.TFile.Open(str(path), "READ")
        if not root_file or root_file.IsZombie():
            raise OSError(
                f"Could not open ROOT shard for {generator}/{campaign}: {path}"
            )
        try:
            weighted_hist = root_file.Get(WEIGHTED_PATH)
            count_hist = root_file.Get(COUNTS_PATH)
            if not weighted_hist:
                raise RuntimeError(
                    f"Missing exact weighted sparse {WEIGHTED_PATH} in {path}"
                )
            if not count_hist:
                raise RuntimeError(
                    f"Missing exact count sparse {COUNTS_PATH} in {path}"
                )
            weighted = unpack_sparse(weighted_hist, f"{path}:{WEIGHTED_PATH}")
            counts = unpack_sparse(count_hist, f"{path}:{COUNTS_PATH}")
            for label, data in (("weighted", weighted), ("counts", counts)):
                class_name = data["class_name"]
                if label in class_names and class_names[label] != class_name:
                    raise TypeError(
                        f"Incompatible {label} sparse class for {generator}/{campaign}: "
                        f"{path} has {class_name}, expected {class_names[label]}"
                    )
                class_names[label] = class_name
            compare_partition(weighted, f"{generator}/{campaign}/{path.name}")
            count_total = counts["metrics"][10]
            if not math.isclose(
                count_total, counts["entries"], rel_tol=1e-9, abs_tol=1e-8
            ):
                raise RuntimeError(
                    f"Count sparse does not recover raw event count for {path}: "
                    f"SumW={count_total}, entries={counts['entries']}"
                )
            for metric, label in (
                (2, "valid CvsLight underflow"),
                (4, "pT(Z) underflow"),
                (6, "Njets underflow"),
                (8, "weight-sign flow"),
            ):
                if counts["metrics"][metric] != 0.0:
                    raise RuntimeError(
                        f"Raw count sparse has unprojected {label} events in {path}: "
                        f"{counts['metrics'][metric]}"
                    )
            weighted_total = sum_packed(weighted_total, weighted)
            counts_total = sum_packed(counts_total, counts)
        finally:
            root_file.Close()

    if weighted_total is None or counts_total is None:
        raise RuntimeError(f"No shard inputs were loaded for {generator}/{campaign}")
    compare_partition(weighted_total, f"{generator}/{campaign}/all_shards")
    if not math.isclose(
        counts_total["metrics"][10], counts_total["entries"],
        rel_tol=1e-9, abs_tol=1e-8,
    ):
        raise RuntimeError(
            f"Summed raw count does not recover entries for {generator}/{campaign}: "
            f"SumW={counts_total['metrics'][10]}, entries={counts_total['entries']}"
        )
    year = next(year for label, year in CAMPAIGNS if label == campaign)
    validation_row = {
        "sample": f"Zll_Z_jets_{SAMPLE_PARTS[generator]}_{year}",
        "generator": generator,
        "campaign": campaign,
        "shards": len(shards),
        "weighted_entries": f"{weighted_total['entries']:.17g}",
        "weighted_sumw": f"{weighted_total['metrics'][10]:.17g}",
        "weighted_sumw2": f"{weighted_total['metrics'][11]:.17g}",
        "count_entries": f"{counts_total['entries']:.17g}",
        "count_sumw": f"{counts_total['metrics'][10]:.17g}",
        "sum_shard_weighted_occupied_bins": weighted_total["occupied_bins"],
        "sum_shard_count_occupied_bins": counts_total["occupied_bins"],
        "status": "validated",
    }
    return weighted_total, counts_total, validation_row


def compare_partition(data: dict[str, np.ndarray], context: str) -> None:
    children_sumw = data["child_sumw"].sum(axis=(3, 5, 6, 7))
    children_sumw2 = data["child_sumw2"].sum(axis=(3, 5, 6, 7))
    if not np.allclose(children_sumw, data["parent_sumw"], rtol=1e-8, atol=1e-9):
        difference = children_sumw - data["parent_sumw"]
        index = np.unravel_index(int(np.argmax(np.abs(difference))), difference.shape)
        raise RuntimeError(
            f"CvsLight child SumW fails sparse parent closure for {context}: "
            f"index={index}, children={children_sumw[index]}, "
            f"parent={data['parent_sumw'][index]}"
        )
    if not np.allclose(children_sumw2, data["parent_sumw2"], rtol=1e-8, atol=1e-9):
        difference = children_sumw2 - data["parent_sumw2"]
        index = np.unravel_index(int(np.argmax(np.abs(difference))), difference.shape)
        raise RuntimeError(
            f"CvsLight child Sumw2 fails sparse parent closure for {context}: "
            f"index={index}, children={children_sumw2[index]}, "
            f"parent={data['parent_sumw2'][index]}"
        )
    metrics = data["metrics"]
    for metric, label in (
        (0, "invalid probability status SumW"),
        (1, "invalid probability status Sumw2"),
        (2, "valid CvsLight underflow SumW"),
        (3, "valid CvsLight underflow Sumw2"),
        (4, "pT(Z) underflow SumW"),
        (5, "pT(Z) underflow Sumw2"),
        (6, "Njets underflow SumW"),
        (7, "Njets underflow Sumw2"),
        (8, "weight-sign flow SumW"),
        (9, "weight-sign flow Sumw2"),
    ):
        if metrics[metric] != 0.0:
            raise RuntimeError(f"Unexpected {label} in {context}: {metrics[metric]}")


def fit_mass_bins(values: np.ndarray) -> np.ndarray:
    return np.asarray(
        (values[1], values[2:14].sum(), values[14:26].sum()),
        dtype=np.float64,
    )


def template_rows_from_sparse(sumw: np.ndarray, sumw2: np.ndarray) -> dict:
    result = {}
    for pt_index, (low, high) in enumerate(PT_BINS):
        for wp_index, (wp, _) in enumerate(WPS):
            for flavour_index, flavour in enumerate(FLAVOURS):
                for child_index, child in enumerate(CHILDREN):
                    region = next(
                        item for item in causal.REGIONS
                        if item.kind == "normal"
                        and item.wp == wp
                        and item.child == child
                    )
                    key = (region.key, flavour, low, high)
                    values = sumw[pt_index, wp_index, flavour_index, child_index]
                    variances = sumw2[pt_index, wp_index, flavour_index, child_index]
                    projected_values = values.sum(axis=(1, 2, 3))
                    projected_variances = variances.sum(axis=(1, 2, 3))
                    result[key] = (fit_mass_bins(projected_values), fit_mass_bins(projected_variances))
    return result


def staged_hist_arrays(root_file, path: str, context: str):
    histogram = root_file.Get(path)
    if not histogram:
        raise RuntimeError(f"Missing staged fit histogram for closure: {context}; {path}")
    if not histogram.InheritsFrom("TH1") or int(histogram.GetDimension()) != 1:
        raise TypeError(
            f"Wrong staged fit histogram class for {context}: {histogram.ClassName()}"
        )
    if int(histogram.GetSumw2N()) <= 0:
        raise RuntimeError(f"Staged fit histogram has no Sumw2 for {context}: {path}")
    n_bins = int(histogram.GetNbinsX())
    if n_bins == 25:
        expected_edges = expected_mass_edges()
        axis = histogram.GetXaxis()
        actual_edges = [float(axis.GetBinLowEdge(i)) for i in range(1, 27)]
        if not np.allclose(actual_edges, expected_edges, rtol=0.0, atol=1e-10):
            raise RuntimeError(f"Staged fit mSV edges differ for {context}: {actual_edges}")
        bins = tuple(range(27))
    elif n_bins == 3:
        expected_edges = (-1000.0, 0.0, 3000.0, 6000.0)
        axis = histogram.GetXaxis()
        actual_edges = tuple(float(axis.GetBinLowEdge(i)) for i in range(1, 5))
        if not np.allclose(actual_edges, expected_edges, rtol=0.0, atol=1e-10):
            raise RuntimeError(f"Staged fit mSV edges differ for {context}: {actual_edges}")
        bins = tuple(range(5))
    else:
        raise RuntimeError(f"Unexpected staged fit mSV bin count for {context}: {n_bins}")
    values = np.asarray([float(histogram.GetBinContent(i)) for i in bins])
    variances = np.asarray([float(histogram.GetBinError(i)) ** 2 for i in bins])
    if np.any(~np.isfinite(values)) or np.any(~np.isfinite(variances)) or np.any(variances < 0):
        raise RuntimeError(f"Invalid staged fit contents or Sumw2 for {context}: {path}")
    return n_bins, values, variances


def sparse_mass_bins(values: np.ndarray, n_bins: int) -> np.ndarray:
    if n_bins == 25:
        return values.copy()
    return np.asarray(
        (values[0], values[1], values[2:14].sum(), values[14:26].sum(), values[26]),
        dtype=np.float64,
    )


def closure_rows(projected: dict, staged_files: dict, generator: str) -> list[dict]:
    sample = causal.PRIMARY[generator]
    root_file = staged_files[sample]
    rows = []
    for pt_index, (low, high) in enumerate(PT_BINS):
        for wp_index, (wp, _) in enumerate(WPS):
            for flavour_index, flavour in enumerate(FLAVOURS):
                for child_index, child in enumerate(CHILDREN):
                    region = next(
                        item for item in causal.REGIONS
                        if item.kind == "normal" and item.wp == wp and item.child == child
                    )
                    path = causal.hist_path(region, flavour, low, high)
                    context = f"{generator}/{wp}/{flavour}/{child}/{low}-{high}"
                    n_bins, expected_y, expected_v = staged_hist_arrays(root_file, path, context)
                    observed_y = sparse_mass_bins(
                        projected["sumw"][pt_index, wp_index, flavour_index, child_index],
                        n_bins,
                    )
                    observed_v = sparse_mass_bins(
                        projected["sumw2"][pt_index, wp_index, flavour_index, child_index],
                        n_bins,
                    )
                    for mass_bin, (y_obs, y_exp, v_obs, v_exp) in enumerate(
                        zip(observed_y, expected_y, observed_v, expected_v, strict=True)
                    ):
                        rows.append({
                            "generator": generator,
                            "working_point": wp,
                            "flavour": flavour,
                            "child": child,
                            "pt_low_GeV": low,
                            "pt_high_GeV": high,
                            "staged_histogram": path,
                            "staged_axis_bins": n_bins,
                            "root_bin_including_flows": mass_bin if n_bins == 25 else mass_bin,
                            "sparse_sumw": f"{y_obs:.17g}",
                            "staged_sumw": f"{y_exp:.17g}",
                            "delta_sumw": f"{y_obs-y_exp:.17g}",
                            "sparse_sumw2": f"{v_obs:.17g}",
                            "staged_sumw2": f"{v_exp:.17g}",
                            "delta_sumw2": f"{v_obs-v_exp:.17g}",
                            "sumw_closed": abs(y_obs-y_exp) <= max(1e-9, 1e-8*max(abs(y_obs),abs(y_exp))),
                            "sumw2_closed": abs(v_obs-v_exp) <= max(1e-9, 1e-8*max(abs(v_obs),abs(v_exp))),
                        })
    return rows


def standardize_campaign(
    source: dict,
    target: dict,
    source_counts: dict,
    target_counts: dict,
    generator: str,
    campaign: str,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, list[dict], list[dict]]:
    source_y = source["child_sumw"]
    source_v = source["child_sumw2"]
    target_y = target["child_sumw"]
    source_count_y = source_counts["child_sumw"]
    target_count_y = target_counts["child_sumw"]
    if (
        np.any(source_y[..., 1] != 0.0)
        or np.any(source_v[..., 1] != 0.0)
        or np.any(target_y[..., 1] != 0.0)
        or np.any(target["child_sumw2"][..., 1] != 0.0)
    ):
        raise RuntimeError(
            f"Zero-sign sparse cells carry non-zero weighted content for "
            f"{generator}/{campaign}"
        )
    y_ptz = source_y.copy()
    v_ptz = source_v.copy()
    y_njets = source_y.copy()
    v_njets = source_v.copy()
    support_rows, factor_rows = [], []

    for pt_index, (low, high) in enumerate(PT_BINS):
        for wp_index, (wp, _) in enumerate(WPS):
            for flavour_index, flavour in enumerate(FLAVOURS):
                for child_index, child in enumerate(CHILDREN):
                    for sign_index in (0, 2):
                        sign_label = SIGN_LABELS[sign_index]
                        sign_factor = -1.0 if sign_index == 0 else 1.0
                        src_group = source_y[
                            pt_index, wp_index, flavour_index, child_index, :, :, :, sign_index
                        ]
                        tar_group = target_y[
                            pt_index, wp_index, flavour_index, child_index, :, :, :, sign_index
                        ]
                        src_abs_z = sign_factor * src_group.sum(axis=(0, 2))
                        tar_abs_z = sign_factor * tar_group.sum(axis=(0, 2))
                        if np.any(src_abs_z < -1e-9) or np.any(tar_abs_z < -1e-9):
                            raise RuntimeError(
                                f"Weight-sign axis disagrees with SumW sign for "
                                f"{generator}/{campaign}/{wp}/{flavour}/{child}/{sign_label}"
                            )
                        src_abs_z = np.maximum(src_abs_z, 0.0)
                        tar_abs_z = np.maximum(tar_abs_z, 0.0)
                        src_total = float(src_abs_z.sum())
                        tar_total = float(tar_abs_z.sum())
                        factor_z = np.ones(4, dtype=np.float64)
                        z_status = "no_source_weight"
                        z_coverage = 0.0
                        z_common = np.zeros(4, dtype=bool)
                        if src_total > 0 and tar_total > 0:
                            z_common = (src_abs_z > 0) & (tar_abs_z > 0)
                            src_common = float(src_abs_z[z_common].sum())
                            tar_common = float(tar_abs_z[z_common].sum())
                            z_coverage = tar_common / tar_total
                            if src_common > 0 and tar_common > 0:
                                factor_z[:] = 0.0
                                factor_z[z_common] = (
                                    (tar_abs_z[z_common] / tar_common)
                                    / (src_abs_z[z_common] / src_common)
                                    * (src_total / src_common)
                                )
                                z_status = "common_support"
                            else:
                                z_status = "no_common_support_retained"
                        elif src_total > 0:
                            z_status = "target_sign_absent_retained"
                        elif tar_total > 0:
                            z_status = "no_source_weight"

                        src_view = y_ptz[
                            pt_index, wp_index, flavour_index, child_index, :, :, :, sign_index
                        ]
                        var_view = v_ptz[
                            pt_index, wp_index, flavour_index, child_index, :, :, :, sign_index
                        ]
                        src_view *= factor_z[np.newaxis, :, np.newaxis]
                        var_view *= factor_z[np.newaxis, :, np.newaxis] ** 2
                        njet_view = y_njets[
                            pt_index, wp_index, flavour_index, child_index, :, :, :, sign_index
                        ]
                        njet_variance_view = v_njets[
                            pt_index, wp_index, flavour_index, child_index, :, :, :, sign_index
                        ]
                        njet_view *= factor_z[np.newaxis, :, np.newaxis]
                        njet_variance_view *= factor_z[np.newaxis, :, np.newaxis] ** 2

                        for z_index, z_label in enumerate(ZPT_LABELS):
                            factor_rows.append({
                                "generator": generator,
                                "campaign": campaign,
                                "stage": "pTZ",
                                "pt_low_GeV": low,
                                "pt_high_GeV": high,
                                "working_point": wp,
                                "flavour": flavour,
                                "child": child,
                                "weight_sign": sign_label,
                                "pTZ_bin_GeV": z_label,
                                "njets_bin": "all",
                                "factor": f"{factor_z[z_index]:.17g}",
                                "target_weight_sum_fraction": (
                                    f"{tar_abs_z[z_index]/tar_total:.17g}" if tar_total > 0 else ""
                                ),
                                "source_weight_sum_fraction": (
                                    f"{src_abs_z[z_index]/src_total:.17g}" if src_total > 0 else ""
                                ),
                            })

                        max_njet_tvd = 0.0
                        nj_coverage_values = []
                        njet_factor_all = np.ones((4, 6), dtype=np.float64)
                        for z_index, z_label in enumerate(ZPT_LABELS):
                            source_after_z = y_njets[
                                pt_index, wp_index, flavour_index, child_index,
                                :, z_index, :, sign_index,
                            ]
                            source_after_z_abs = sign_factor * source_after_z
                            source_njet = source_after_z_abs.sum(axis=0)
                            target_njet = sign_factor * target_y[
                                pt_index, wp_index, flavour_index, child_index,
                                :, z_index, :, sign_index,
                            ].sum(axis=0)
                            source_njet = np.maximum(source_njet, 0.0)
                            target_njet = np.maximum(target_njet, 0.0)
                            source_njet_total = float(source_njet.sum())
                            target_njet_total = float(target_njet.sum())
                            factor_njet = np.ones(6, dtype=np.float64)
                            njet_coverage = (
                                1.0
                                if source_njet_total == 0 and target_njet_total == 0
                                else 0.0
                            )
                            if source_njet_total > 0 and target_njet_total > 0:
                                common_njet = (source_njet > 0) & (target_njet > 0)
                                source_njet_common = float(source_njet[common_njet].sum())
                                target_njet_common = float(target_njet[common_njet].sum())
                                njet_coverage = target_njet_common / target_njet_total
                                if source_njet_common > 0 and target_njet_common > 0:
                                    factor_njet[:] = 0.0
                                    factor_njet[common_njet] = (
                                        (target_njet[common_njet] / target_njet_common)
                                        / (source_njet[common_njet] / source_njet_common)
                                        * (source_njet_total / source_njet_common)
                                    )
                                    post_frac = (
                                        source_njet[common_njet] * factor_njet[common_njet]
                                        / source_njet_total
                                    )
                                    tar_frac = target_njet[common_njet] / target_njet_common
                                    max_njet_tvd = max(
                                        max_njet_tvd,
                                        0.5 * float(np.abs(post_frac - tar_frac).sum()),
                                    )
                            elif source_njet_total > 0:
                                njet_coverage = 0.0
                            nj_coverage_values.append(njet_coverage)
                            njet_factor_all[z_index] = factor_njet
                            source_after_z *= factor_njet[np.newaxis, :]
                            v_view = v_njets[
                                pt_index, wp_index, flavour_index, child_index,
                                :, z_index, :, sign_index,
                            ]
                            v_view *= factor_njet[np.newaxis, :] ** 2

                            for njet_index, njet_label in enumerate(NJET_LABELS):
                                factor_rows.append({
                                    "generator": generator,
                                    "campaign": campaign,
                                    "stage": "Njets_given_pTZ",
                                    "pt_low_GeV": low,
                                    "pt_high_GeV": high,
                                    "working_point": wp,
                                    "flavour": flavour,
                                    "child": child,
                                    "weight_sign": sign_label,
                                    "pTZ_bin_GeV": z_label,
                                    "njets_bin": njet_label,
                                    "factor": f"{factor_njet[njet_index]:.17g}",
                                    "target_weight_sum_fraction": (
                                        f"{target_njet[njet_index]/target_njet_total:.17g}"
                                        if target_njet_total > 0 else ""
                                    ),
                                    "source_weight_sum_fraction": (
                                        f"{source_njet[njet_index]/source_njet_total:.17g}"
                                        if source_njet_total > 0 else ""
                                    ),
                                })

                        pre_values = source_y[
                            pt_index, wp_index, flavour_index, child_index, :, :, :, sign_index
                        ]
                        post_values = y_njets[
                            pt_index, wp_index, flavour_index, child_index, :, :, :, sign_index
                        ]
                        pre_variance = source_v[
                            pt_index, wp_index, flavour_index, child_index, :, :, :, sign_index
                        ]
                        post_variance = v_njets[
                            pt_index, wp_index, flavour_index, child_index, :, :, :, sign_index
                        ]
                        source_abs_total = sign_factor * float(pre_values.sum())
                        source_abs_post = sign_factor * float(post_values.sum())
                        if not math.isclose(
                            source_abs_total, source_abs_post,
                            rel_tol=1e-8, abs_tol=1e-9,
                        ):
                            raise RuntimeError(
                                f"pTZ/Njets standardisation changed source total for "
                                f"{generator}/{campaign}/{wp}/{flavour}/{child}/{sign_label}: "
                                f"{source_abs_total} -> {source_abs_post}"
                            )
                        ptz_after = sign_factor * y_ptz[
                            pt_index, wp_index, flavour_index, child_index, :, :, :, sign_index
                        ].sum(axis=(0, 2))
                        ptz_after_njets = sign_factor * post_values.sum(axis=(0, 2))
                        if not np.allclose(
                            ptz_after, ptz_after_njets, rtol=1e-8, atol=1e-9
                        ):
                            raise RuntimeError(
                                f"Njets step changed the standardized pT(Z) distribution for "
                                f"{generator}/{campaign}/{wp}/{flavour}/{child}/{sign_label}: "
                                f"{ptz_after} -> {ptz_after_njets}"
                            )
                        ptz_tvd = ""
                        if src_total > 0 and tar_total > 0 and z_common.any():
                            source_common_after = float(ptz_after[z_common].sum())
                            target_common = float(tar_abs_z[z_common].sum())
                            if source_common_after > 0 and target_common > 0:
                                ptz_tvd = f"{0.5*np.abs(ptz_after[z_common]/source_common_after - tar_abs_z[z_common]/target_common).sum():.17g}"
                        source_var_total = float(pre_variance.sum())
                        source_var_post = float(post_variance.sum())
                        neff_before = (
                            source_abs_total**2 / source_var_total if source_var_total > 0 else 0.0
                        )
                        neff_after = (
                            source_abs_post**2 / source_var_post if source_var_post > 0 else 0.0
                        )
                        raw_source_count = float(source_count_y[
                            pt_index, wp_index, flavour_index, child_index, :, :, :, sign_index
                        ].sum())
                        raw_target_count = float(target_count_y[
                            pt_index, wp_index, flavour_index, child_index, :, :, :, sign_index
                        ].sum())
                        factor_values = np.concatenate((factor_z, njet_factor_all.ravel()))
                        nonzero_factors = factor_values[factor_values > 0]
                        support_rows.append({
                            "generator": generator,
                            "campaign": campaign,
                            "pt_low_GeV": low,
                            "pt_high_GeV": high,
                            "working_point": wp,
                            "flavour": flavour,
                            "child": child,
                            "weight_sign": sign_label,
                            "support_status": z_status,
                            "source_abs_sumw_before": f"{source_abs_total:.17g}",
                            "target_abs_sumw": f"{tar_total:.17g}",
                            "source_raw_count": f"{raw_source_count:.17g}",
                            "target_raw_count": f"{raw_target_count:.17g}",
                            "pTZ_target_support_fraction": f"{z_coverage:.17g}",
                            "Njets_target_support_fraction_min": (
                                f"{min(nj_coverage_values):.17g}" if nj_coverage_values else ""
                            ),
                            "Njets_target_support_fraction_mean": (
                                f"{float(np.mean(nj_coverage_values)):.17g}"
                                if nj_coverage_values else ""
                            ),
                            "pTZ_TVD_on_common_support": ptz_tvd,
                            "max_abs_pTZ_factor": f"{float(np.max(np.abs(factor_z))):.17g}",
                            "max_abs_Njets_factor": (
                                f"{float(np.max(np.abs(njet_factor_all))):.17g}"
                            ),
                            "min_positive_factor": (
                                f"{float(np.min(nonzero_factors)):.17g}"
                                if nonzero_factors.size else ""
                            ),
                            "effective_events_before": f"{neff_before:.17g}",
                            "effective_events_after": f"{neff_after:.17g}",
                            "conditional_Njets_max_TVD": f"{max_njet_tvd:.17g}",
                        })

                    zero_source_count = float(source_count_y[
                        pt_index, wp_index, flavour_index, child_index, :, :, :, 1
                    ].sum())
                    zero_target_count = float(target_count_y[
                        pt_index, wp_index, flavour_index, child_index, :, :, :, 1
                    ].sum())
                    support_rows.append({
                        "generator": generator,
                        "campaign": campaign,
                        "pt_low_GeV": low,
                        "pt_high_GeV": high,
                        "working_point": wp,
                        "flavour": flavour,
                        "child": child,
                        "weight_sign": "zero",
                        "support_status": "zero_weight_events_counted_not_reweighted",
                        "source_abs_sumw_before": "0",
                        "target_abs_sumw": "0",
                        "source_raw_count": f"{zero_source_count:.17g}",
                        "target_raw_count": f"{zero_target_count:.17g}",
                        "pTZ_target_support_fraction": "",
                        "Njets_target_support_fraction_min": "",
                        "Njets_target_support_fraction_mean": "",
                        "max_abs_pTZ_factor": "",
                        "max_abs_Njets_factor": "",
                        "min_positive_factor": "",
                        "effective_events_before": "",
                        "effective_events_after": "",
                        "conditional_Njets_max_TVD": "",
                        "pTZ_TVD_on_common_support": "",
                    })

    return y_ptz, v_ptz, y_njets, v_njets, support_rows, factor_rows


def add_template_totals(destination: dict, source: dict) -> None:
    for key, (values, variances) in source.items():
        if key not in destination:
            destination[key] = (values.copy(), variances.copy())
        else:
            old_values, old_variances = destination[key]
            destination[key] = (old_values + values, old_variances + variances)


def complete_source(templates: dict, generator: str, override: dict | None) -> dict:
    sample = causal.PRIMARY[generator]
    result = {}
    for region in causal.REGIONS:
        for flavour in causal.FLAVOURS:
            for low, high in PT_BINS:
                key = (region.key, flavour, low, high)
                if override is not None and region.kind == "normal" and key in override:
                    result[key] = override[key]
                else:
                    result[key] = templates[(sample, *key)]
    return result


def write_rows(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write an empty result: {path}")
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite existing result: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def negative_weight_support_rows(signed_stats: dict) -> list[dict]:
    rows = []
    mass_edges = expected_mass_edges()
    for generator in GENERATORS:
        sumw = signed_stats[generator]["sumw"]
        sumw2 = signed_stats[generator]["sumw2"]
        raw = signed_stats[generator]["raw"]
        for pt_index, (pt_low, pt_high) in enumerate(PT_BINS):
            for wp_index, (working_point, _) in enumerate(WPS):
                for flavour_index, flavour in enumerate(FLAVOURS):
                    for child_index, child in enumerate(CHILDREN):
                        for mass_index in range(sumw.shape[4]):
                            if mass_index == 0:
                                mass_low, mass_high = "underflow", f"<{mass_edges[0]:g}"
                            elif mass_index == len(mass_edges):
                                mass_low, mass_high = f">={mass_edges[-1]:g}", "overflow"
                            else:
                                mass_low = f"{mass_edges[mass_index - 1]:g}"
                                mass_high = f"{mass_edges[mass_index]:g}"
                            negative_sumw = float(
                                sumw[pt_index, wp_index, flavour_index, child_index, mass_index, 0]
                            )
                            zero_sumw = float(
                                sumw[pt_index, wp_index, flavour_index, child_index, mass_index, 1]
                            )
                            positive_sumw = float(
                                sumw[pt_index, wp_index, flavour_index, child_index, mass_index, 2]
                            )
                            negative_sumw2 = float(
                                sumw2[pt_index, wp_index, flavour_index, child_index, mass_index, 0]
                            )
                            zero_sumw2 = float(
                                sumw2[pt_index, wp_index, flavour_index, child_index, mass_index, 1]
                            )
                            positive_sumw2 = float(
                                sumw2[pt_index, wp_index, flavour_index, child_index, mass_index, 2]
                            )
                            negative_raw = float(
                                raw[pt_index, wp_index, flavour_index, child_index, mass_index, 0]
                            )
                            zero_raw = float(
                                raw[pt_index, wp_index, flavour_index, child_index, mass_index, 1]
                            )
                            positive_raw = float(
                                raw[pt_index, wp_index, flavour_index, child_index, mass_index, 2]
                            )
                            if negative_sumw > 1e-8 or positive_sumw < -1e-8:
                                raise RuntimeError(
                                    f"Weight-sign axis disagrees with SumW for "
                                    f"{generator}/{working_point}/{flavour}/{child}/"
                                    f"mSV root bin {mass_index}: "
                                    f"negative={negative_sumw}, positive={positive_sumw}"
                                )
                            if zero_sumw != 0.0 or zero_sumw2 != 0.0:
                                raise RuntimeError(
                                    f"Zero-sign cell has weighted content for "
                                    f"{generator}/{working_point}/{flavour}/{child}/"
                                    f"mSV root bin {mass_index}"
                                )
                            sumw_signed = positive_sumw + negative_sumw
                            sumw2_total = positive_sumw2 + negative_sumw2
                            sumw_abs = positive_sumw - negative_sumw
                            weighted_raw = positive_raw + negative_raw
                            rows.append({
                                "generator": generator,
                                "working_point": working_point,
                                "pt_low_GeV": pt_low,
                                "pt_high_GeV": pt_high,
                                "flavour": flavour,
                                "child": child,
                                "mSV_root_bin_including_flows": mass_index,
                                "mSV_bin_low_GeV": mass_low,
                                "mSV_bin_high_GeV": mass_high,
                                "positive_raw_count": f"{positive_raw:.17g}",
                                "negative_raw_count": f"{negative_raw:.17g}",
                                "zero_weight_raw_count": f"{zero_raw:.17g}",
                                "total_raw_count": f"{positive_raw + negative_raw + zero_raw:.17g}",
                                "negative_weight_fraction": (
                                    f"{negative_raw / weighted_raw:.17g}" if weighted_raw > 0 else ""
                                ),
                                "positive_sumw": f"{positive_sumw:.17g}",
                                "negative_sumw": f"{negative_sumw:.17g}",
                                "sumw_signed": f"{sumw_signed:.17g}",
                                "sumw_abs": f"{sumw_abs:.17g}",
                                "sumw2_positive": f"{positive_sumw2:.17g}",
                                "sumw2_negative": f"{negative_sumw2:.17g}",
                                "sumw2_total": f"{sumw2_total:.17g}",
                                "neff_positive": (
                                    f"{positive_sumw**2 / positive_sumw2:.17g}"
                                    if positive_sumw2 > 0 else ""
                                ),
                                "neff_negative": (
                                    f"{negative_sumw**2 / negative_sumw2:.17g}"
                                    if negative_sumw2 > 0 else ""
                                ),
                                "neff_signed": (
                                    f"{sumw_signed**2 / sumw2_total:.17g}"
                                    if sumw2_total > 0 else ""
                                ),
                                "neff_abs_sumw": (
                                    f"{sumw_abs**2 / sumw2_total:.17g}"
                                    if sumw2_total > 0 else ""
                                ),
                                "net_to_abs_sumw": (
                                    f"{sumw_signed / sumw_abs:.17g}" if sumw_abs > 0 else ""
                                ),
                            })
    return rows


def influence_rows(
    templates: dict,
    truth: dict,
    generator: str,
    overrides: dict[str, dict | None],
) -> list[dict]:
    result = []
    config = causal.config_path(generator)
    if not config.is_file():
        raise FileNotFoundError(f"Missing generated fit config for {generator}: {config}")
    anti_expr = causal.parse_all_anti_expressions(config)
    nominal_sherpa = complete_source(templates, "Sherpa", None)

    for environment_stage, override in overrides.items():
        source = complete_source(templates, generator, override)
        shape_variants = [("none", source, None)]
        z2_source = {}
        z2_support = {
            "unsupported_shape_bins": 0,
            "unsupported_shape_groups": 0,
            "signed_shape_groups": 0,
            "uncovered_nominal_shape_sumw": 0.0,
            "nominal_shape_sumw": 0.0,
        }
        for low, high in PT_BINS:
            transformed, support = causal.make_oracle(
                generator, source, nominal_sherpa, (low, high), "Z2_conditional_msv"
            )
            z2_source.update(transformed)
            for name, value in support.items():
                z2_support[name] += value
        shape_variants.append(("Z2_conditional_msv", z2_source, z2_support))

        for shape_oracle, source_data, support in shape_variants:
            rows, _ = causal.component_rows_for_oracle(
                generator,
                f"{environment_stage}/{shape_oracle}",
                source_data,
                templates,
                truth,
                anti_expr,
            )
            leverage = causal.fit_leverage_summary(rows, generator, config)
            pulls = [
                item["delta"] / item["sigma"]
                for item in leverage["shifts"].values()
            ]
            result.append({
                "generator": generator,
                "environment_stage": environment_stage,
                "shape_oracle": shape_oracle,
                "fit_cell_count": leverage["cell_count"],
                "source_chi2_after_profiled_Norm_Zll": f"{leverage['raw_chi2_after_norm']:.17g}",
                "source_chi2_reduction_vs_baseline_fraction": "",
                "chi2_after_all_SFl_directions": (
                    f"{leverage['chi2_after_all_sfl_directions']:.17g}"
                ),
                "SFl_leverage_chi2": f"{leverage['sf_leverage_chi2']:.17g}",
                "SFl_leverage_reduction_vs_baseline_fraction": "",
                "delta_SFl90_60_140": (
                    f"{leverage['shifts']['SFl_pcbt90_60_140']['delta']:.17g}"
                ),
                "delta_SFl85_60_140": (
                    f"{leverage['shifts']['SFl_pcbt85_60_140']['delta']:.17g}"
                ),
                "SFl_bias_pull_rms": (
                    f"{math.sqrt(float(np.mean(np.square(pulls)))):.17g}"
                ),
                "SFl_bias_pull_max_abs": f"{max(abs(item) for item in pulls):.17g}",
                "unsupported_shape_bins": (
                    "" if support is None else str(support["unsupported_shape_bins"])
                ),
                "unsupported_shape_groups": (
                    "" if support is None else str(support["unsupported_shape_groups"])
                ),
                "signed_shape_groups": (
                    "" if support is None else str(support["signed_shape_groups"])
                ),
                "uncovered_nominal_shape_fraction": (
                    ""
                    if support is None or support["nominal_shape_sumw"] <= 0
                    else f"{support['uncovered_nominal_shape_sumw']/support['nominal_shape_sumw']:.17g}"
                ),
                "scope": (
                    "normal-WP pTZ/Njets intervention only; HIER3 and common backgrounds "
                    "retained from exact staged inputs; diagonal Sumw2 source oracle"
                ),
            })
    baseline_by_shape = {
        row["shape_oracle"]: row
        for row in result
        if row["environment_stage"] == "baseline"
    }
    for row in result:
        baseline = baseline_by_shape[row["shape_oracle"]]
        current_raw = float(row["source_chi2_after_profiled_Norm_Zll"])
        baseline_raw = float(baseline["source_chi2_after_profiled_Norm_Zll"])
        current_leverage = float(row["SFl_leverage_chi2"])
        baseline_leverage = float(baseline["SFl_leverage_chi2"])
        row["source_chi2_reduction_vs_baseline_fraction"] = (
            f"{(baseline_raw-current_raw)/baseline_raw:.17g}"
            if baseline_raw > 0 else ""
        )
        row["SFl_leverage_reduction_vs_baseline_fraction"] = (
            f"{(baseline_leverage-current_leverage)/baseline_leverage:.17g}"
            if baseline_leverage > 0 else ""
        )
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=DEFAULT_INPUT_DIR)
    parser.add_argument("--results-dir", type=Path, default=RESULTS)
    args = parser.parse_args()

    shards_by_source = validate_shard_inventory(args.input_dir)
    declare_sparse_aggregator()
    staged_files = causal.load_files()
    try:
        causal.verify_partitions(staged_files)
        staged_templates = causal.load_templates(staged_files)
        truth = causal.load_direct_truth()

        projected = {
            generator: {
                "sumw": np.zeros((4, 5, 3, 2, 27), dtype=np.float64),
                "sumw2": np.zeros((4, 5, 3, 2, 27), dtype=np.float64),
            }
            for generator in GENERATORS
        }
        signed_stats = {
            generator: {
                key: np.zeros((4, 5, 3, 2, 27, 3), dtype=np.float64)
                for key in ("sumw", "sumw2", "raw")
            }
            for generator in GENERATORS
        }
        env_overrides = {
            generator: {"pTZ": {}, "pTZ+Njets": {}}
            for generator in ALT_GENERATORS
        }
        support_rows = []
        factor_rows = []
        shard_validation_rows = []

        for campaign, year in CAMPAIGNS:
            sherpa_weighted, sherpa_counts, sherpa_validation = load_campaign_shards(
                shards_by_source[("Sherpa", campaign)], "Sherpa", campaign
            )
            shard_validation_rows.append(sherpa_validation)
            compare_partition(sherpa_weighted, f"Sherpa/{campaign}")
            target_children = sherpa_weighted["child_sumw"]
            target_variances = sherpa_weighted["child_sumw2"]
            signed_stats["Sherpa"]["sumw"] += target_children.sum(axis=(5, 6))
            signed_stats["Sherpa"]["sumw2"] += target_variances.sum(axis=(5, 6))
            signed_stats["Sherpa"]["raw"] += sherpa_counts["child_sumw"].sum(axis=(5, 6))
            target_projected = target_children.sum(axis=(5, 6, 7))
            target_projected_v = target_variances.sum(axis=(5, 6, 7))
            projected["Sherpa"]["sumw"] += target_projected
            projected["Sherpa"]["sumw2"] += target_projected_v

            for generator in ALT_GENERATORS:
                source_weighted, source_counts, source_validation = load_campaign_shards(
                    shards_by_source[(generator, campaign)], generator, campaign
                )
                shard_validation_rows.append(source_validation)
                compare_partition(source_weighted, f"{generator}/{campaign}")
                signed_stats[generator]["sumw"] += source_weighted["child_sumw"].sum(
                    axis=(5, 6)
                )
                signed_stats[generator]["sumw2"] += source_weighted["child_sumw2"].sum(
                    axis=(5, 6)
                )
                signed_stats[generator]["raw"] += source_counts["child_sumw"].sum(
                    axis=(5, 6)
                )
                source_projected = source_weighted["child_sumw"].sum(axis=(5, 6, 7))
                source_projected_v = source_weighted["child_sumw2"].sum(axis=(5, 6, 7))
                projected[generator]["sumw"] += source_projected
                projected[generator]["sumw2"] += source_projected_v

                (
                    p_tz_y,
                    p_tz_v,
                    p_tz_njets_y,
                    p_tz_njets_v,
                    campaign_support,
                    campaign_factors,
                ) = standardize_campaign(
                    source_weighted,
                    sherpa_weighted,
                    source_counts,
                    sherpa_counts,
                    generator,
                    campaign,
                )
                support_rows.extend(campaign_support)
                factor_rows.extend(campaign_factors)

                add_template_totals(
                    env_overrides[generator]["pTZ"],
                    template_rows_from_sparse(p_tz_y, p_tz_v),
                )
                add_template_totals(
                    env_overrides[generator]["pTZ+Njets"],
                    template_rows_from_sparse(p_tz_njets_y, p_tz_njets_v),
                )

        write_rows(
            args.results_dir / "ZLL_ENVIRONMENT_SHARD_VALIDATION.csv",
            shard_validation_rows,
        )

        closure = []
        all_closed = True
        for generator in GENERATORS:
            generator_rows = closure_rows(projected[generator], staged_files, generator)
            closure.extend(generator_rows)
            all_closed = all(
                bool(row["sumw_closed"]) and bool(row["sumw2_closed"])
                for row in generator_rows
            ) and all_closed
        closure_path = args.results_dir / "ZLL_ENVIRONMENT_BASELINE_CLOSURE.csv"
        write_rows(closure_path, closure)
        if not all_closed:
            failures = [
                row for row in closure
                if not bool(row["sumw_closed"]) or not bool(row["sumw2_closed"])
            ]
            raise RuntimeError(
                "Full sparse baseline does not close to staged 1D inputs; "
                f"{len(failures)} content/error bins differ. See {closure_path}"
            )

        negative_support_path = args.results_dir / "ZLL_NEGATIVE_WEIGHT_SUPPORT.csv"
        write_rows(negative_support_path, negative_weight_support_rows(signed_stats))

        overrides_by_generator = {
            generator: {
                "baseline": None,
                "pTZ": env_overrides[generator]["pTZ"],
                "pTZ+Njets": env_overrides[generator]["pTZ+Njets"],
            }
            for generator in ALT_GENERATORS
        }
        comparison_rows = []
        for generator in ALT_GENERATORS:
            comparison_rows.extend(
                influence_rows(
                    staged_templates,
                    truth,
                    generator,
                    overrides_by_generator[generator],
                )
            )
        write_rows(
            args.results_dir / "ZLL_ENVIRONMENT_STANDARDIZATION.csv",
            comparison_rows,
        )
        write_rows(
            args.results_dir / "ZLL_ENVIRONMENT_STANDARDIZATION_SUPPORT.csv",
            support_rows,
        )
        write_rows(
            args.results_dir / "ZLL_ENVIRONMENT_STANDARDIZATION_FACTORS.csv",
            factor_rows,
        )
        print(f"Baseline source closure: {closure_path}")
        print(f"Signed-weight support: {negative_support_path}")
        print(f"Environment/oracle comparison: {args.results_dir / 'ZLL_ENVIRONMENT_STANDARDIZATION.csv'}")
        print(f"Support summary: {args.results_dir / 'ZLL_ENVIRONMENT_STANDARDIZATION_SUPPORT.csv'}")
        print(f"Factors: {args.results_dir / 'ZLL_ENVIRONMENT_STANDARDIZATION_FACTORS.csv'}")
    finally:
        for root_file in staged_files.values():
            root_file.Close()


if __name__ == "__main__":
    main()
