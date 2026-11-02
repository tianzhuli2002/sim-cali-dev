#!/usr/bin/env python3
"""Screen raw-GN2 thresholds for the Zll 65-0 SFl Fisher information."""

from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import numpy as np
import ROOT


CAMPAIGN = Path(__file__).resolve().parents[1]
REPOSITORY = CAMPAIGN.parents[1]
POSTPROCESS = REPOSITORY / "Postprocess"
sys.path.insert(0, str(REPOSITORY))
sys.path.insert(0, str(POSTPROCESS))
sys.path.insert(0, str(CAMPAIGN / "tools"))

from projection_core import _read_parent, _reset, _value
from zll_projection import (
    PCBT_RANK,
    RAW_ZLL_TRUTH_PARENT,
    RAW_ZLL_TRUTH_VARIABLES,
    _project_zll_raw_category,
    _shared_zll_raw_reduced_parent,
    _set_zll_flavour,
)
from scan_zll_sf65_partition import profiled_information


OUTPUT = CAMPAIGN / "results" / "ZLL_SF65_RAW_GN2_THRESHOLD_SCAN.csv"
INPUT_ROOT = Path("/data/leet/FFTutorial/sim_cali_postprocess_16_10/all")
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
FLAVOUR_CODES = {"l": 0, "c": 1, "b": 2}
THRESHOLDS = (2.5, 3.0, 3.5, 4.0, 4.5)
CATEGORIES = ("low", "high", "invalid")
ALL_SAMPLES = (SAMPLES["nominal"], SAMPLES["alternative"], *SAMPLES["backgrounds"])


def _open_sources():
    root_files = {}
    source_paths = {}
    for sample in ALL_SAMPLES:
        path = INPUT_ROOT / f"{sample}_run3.root"
        if not path.is_file():
            raise FileNotFoundError(f"Missing exact Zll source file: {path}")
        handle = ROOT.TFile.Open(str(path), "READ")
        if not handle or handle.IsZombie():
            raise RuntimeError(f"Cannot open exact Zll source file: {path}")
        root_files[sample] = handle
        source_paths[sample] = path.resolve()
    return root_files, source_paths


def _hist_arrays(histogram) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if not histogram or histogram.ClassName() != "TH1D" or int(histogram.GetDimension()) != 1:
        raise RuntimeError(
            "Expected one-dimensional TH1D from raw-GN2 projection; got "
            f"{None if not histogram else histogram.ClassName()}"
        )
    bins = int(histogram.GetNbinsX())
    sumw = np.asarray(
        [float(histogram.GetBinContent(index)) for index in range(bins + 2)],
        dtype=float,
    )
    sumw2 = np.asarray(
        [float(histogram.GetBinError(index)) ** 2 for index in range(bins + 2)],
        dtype=float,
    )
    edges = np.asarray(
        [float(histogram.GetXaxis().GetBinLowEdge(index)) for index in range(1, bins + 1)]
        + [float(histogram.GetXaxis().GetBinUpEdge(bins))],
        dtype=float,
    )
    if not np.all(np.isfinite(sumw)) or not np.all(np.isfinite(sumw2)):
        raise RuntimeError("Raw-GN2 projection contains non-finite contents or errors")
    return sumw, sumw2, edges


def _project(reduced, axes, rank: int, flavour_code: int | None,
             category: str | None, threshold: float):
    if category is None:
        _reset(reduced)
        _value(reduced.GetAxis(axes["rank"]), rank)
        _set_zll_flavour(reduced.GetAxis(axes["flavour"]), flavour_code)
        histogram = reduced.Projection(axes["sv"])
        histogram.SetDirectory(0)
        return histogram
    return _project_zll_raw_category(
        reduced, axes, rank, flavour_code, category, threshold, False
    )


def _exact_zero(values: np.ndarray, variances: np.ndarray, context: str) -> None:
    if np.any(values != 0.0) or np.any(variances != 0.0):
        raise RuntimeError(f"Omitted invalid raw-score category is non-zero: {context}")


def _check_closure(parent, children, context: str) -> None:
    parent_sumw, parent_sumw2, parent_edges = parent
    children_sumw = np.zeros_like(parent_sumw)
    children_sumw2 = np.zeros_like(parent_sumw2)
    for child in children:
        sumw, sumw2, edges = child
        if not np.array_equal(parent_edges, edges):
            raise RuntimeError(f"Raw-score partition has incompatible mSV binning: {context}")
        children_sumw += sumw
        children_sumw2 += sumw2
    if not np.allclose(parent_sumw, children_sumw, rtol=1e-9, atol=1e-8):
        raise RuntimeError(f"Raw-score partition SumW does not close: {context}")
    if not np.allclose(parent_sumw2, children_sumw2, rtol=1e-9, atol=1e-8):
        raise RuntimeError(f"Raw-score partition SumW2 does not close: {context}")


def _finite_purity(light: float, bottom: float, charm: float, other: float) -> float | None:
    components = (light, bottom, charm, other)
    if not all(math.isfinite(value) for value in components):
        raise RuntimeError(f"Non-finite light-purity components: {components}")
    total = sum(components)
    if total == 0.0 and all(value == 0.0 for value in components):
        return None
    if not math.isfinite(total) or total <= 0:
        raise RuntimeError(f"Invalid light-purity denominator: {total}")
    return light / total


def _run_cell(tagger, pt, root_files, source_paths, rank):
    reduced_by_sample = {}
    axes_by_sample = {}
    for sample in ALL_SAMPLES:
        parent = _read_parent(
            root_files[sample], RAW_ZLL_TRUTH_PARENT, RAW_ZLL_TRUTH_VARIABLES
        )
        reduced, axes = _shared_zll_raw_reduced_parent(
            parent, float(pt[0]), float(pt[1]), False, tagger
        )
        parent.Delete()
        reduced_by_sample[sample] = reduced
        axes_by_sample[sample] = axes

    try:
        projections = {}
        inclusive_compositions = {}
        reference_msv_edges = None
        for sample in ALL_SAMPLES:
            flavours = FLAVOURS if sample == SAMPLES["nominal"] else (None,)
            for flavour in flavours:
                flavour_code = None if flavour is None else FLAVOUR_CODES[flavour]
                reduced = reduced_by_sample[sample]
                axes = axes_by_sample[sample]
                parent_hist = _project(reduced, axes, rank, flavour_code, None, 3.5)
                parent_values = _hist_arrays(parent_hist)
                parent_hist.Delete()
                if reference_msv_edges is None:
                    reference_msv_edges = parent_values[2]
                elif not np.array_equal(reference_msv_edges, parent_values[2]):
                    raise RuntimeError(
                        f"Incompatible mSV axes across source samples: "
                        f"tagger={tagger}, pT={pt}, sample={sample}, flavour={flavour}"
                    )
                inclusive_compositions[(sample, flavour)] = parent_values[0][1:-1]

                invalid_hist = _project(
                    reduced, axes, rank, flavour_code, "invalid", 3.5
                )
                invalid = _hist_arrays(invalid_hist)
                invalid_hist.Delete()
                _exact_zero(
                    invalid[0], invalid[1],
                    f"sample={sample}, tagger={tagger}, flavour={flavour}, pT={pt}",
                )

                for threshold in THRESHOLDS:
                    children = []
                    for category in ("low", "high"):
                        histogram = _project(
                            reduced, axes, rank, flavour_code, category, threshold
                        )
                        child = _hist_arrays(histogram)
                        histogram.Delete()
                        children.append(child)
                        projections[(sample, flavour, threshold, category)] = child[0][1:-1]
                    _check_closure(
                        parent_values,
                        [*children, invalid],
                        f"sample={sample}, tagger={tagger}, flavour={flavour}, "
                        f"pT={pt}, threshold={threshold:g}",
                    )

        rows = []
        nominal_name = SAMPLES["nominal"]
        alternative_name = SAMPLES["alternative"]
        inclusive_derivatives = np.column_stack([
            inclusive_compositions[(nominal_name, flavour)] for flavour in FLAVOURS
        ])
        inclusive_expected = inclusive_compositions[(alternative_name, None)].copy()
        for sample in SAMPLES["backgrounds"]:
            inclusive_expected += inclusive_compositions[(sample, None)]
        _, _, inclusive_profiled, _ = profiled_information(
            inclusive_derivatives, inclusive_expected
        )
        if not math.isfinite(inclusive_profiled) or inclusive_profiled <= 0:
            raise RuntimeError(
                f"Invalid inclusive SFl information for {tagger}, pT={pt}: "
                f"{inclusive_profiled}"
            )

        for threshold in THRESHOLDS:
            nominal_derivatives = []
            expected_parts = []
            mcstat_parts = []
            category_yields = {}
            for category in ("low", "high"):
                flav_bins = [
                    projections[(nominal_name, flavour, threshold, category)]
                    for flavour in FLAVOURS
                ]
                nominal_derivatives.append(np.column_stack(flav_bins))
                alt = projections[(alternative_name, None, threshold, category)]
                alt_var = None
                for sample in SAMPLES["backgrounds"]:
                    background = projections[(sample, None, threshold, category)]
                    background_var = _variance_projection(
                        reduced_by_sample[sample], axes_by_sample[sample],
                        rank, None, threshold, category,
                    )
                    alt = alt + background
                    alt_var = background_var if alt_var is None else alt_var + background_var
                alt_var = _variance_projection(
                    reduced_by_sample[alternative_name], axes_by_sample[alternative_name],
                    rank, None, threshold, category,
                ) + alt_var
                expected_parts.append(alt)
                mcstat_parts.append(alt_var)

                category_yields[category] = {
                    flavour: float(np.sum(projections[(nominal_name, flavour, threshold, category)]))
                    for flavour in FLAVOURS
                }
                category_yields[category]["other_background"] = sum(
                    float(np.sum(projections[(sample, None, threshold, category)]))
                    for sample in SAMPLES["backgrounds"]
                )
                category_yields[category]["expected_alt_plus_background"] = float(np.sum(alt))
                values = category_yields[category]
                values["light_purity"] = _finite_purity(
                    values["l"], values["b"], values["c"], values["other_background"]
                )
                values["support_status"] = (
                    "zero nominal support" if values["light_purity"] is None
                    else "nominal support present"
                )

            derivatives = np.concatenate(nominal_derivatives, axis=0)
            expected = np.concatenate(expected_parts)
            mcstat = np.concatenate(mcstat_parts)
            row = {
                "tagger": tagger,
                "pt_low": pt[0],
                "pt_high": pt[1],
                "partition": "raw_gn2_lt_ge",
                "threshold": threshold,
                "screen_status": "screened",
                "failure_reason": "",
                "n_fit_bins": int(len(expected)),
                "n_positive_expectation_bins": int(np.count_nonzero(expected > 0)),
                "expected_sumw": float(np.sum(expected)),
                "expected_sumw2": float(np.sum(mcstat)),
                "nominal_N_l_low": category_yields["low"]["l"],
                "nominal_N_c_low": category_yields["low"]["c"],
                "nominal_N_b_low": category_yields["low"]["b"],
                "nominal_other_low": category_yields["low"]["other_background"],
                "nominal_light_purity_low": category_yields["low"]["light_purity"],
                "nominal_support_status_low": category_yields["low"]["support_status"],
                "expected_alt_plus_background_low": category_yields["low"]["expected_alt_plus_background"],
                "nominal_N_l_high": category_yields["high"]["l"],
                "nominal_N_c_high": category_yields["high"]["c"],
                "nominal_N_b_high": category_yields["high"]["b"],
                "nominal_other_high": category_yields["high"]["other_background"],
                "nominal_light_purity_high": category_yields["high"]["light_purity"],
                "nominal_support_status_high": category_yields["high"]["support_status"],
                "expected_alt_plus_background_high": category_yields["high"]["expected_alt_plus_background"],
                "input_sources": ";".join(str(source_paths[sample]) for sample in ALL_SAMPLES),
                "metric_note": "mSV-bin Poisson Fisher; nominal b/c/l derivatives; MadGraph plus nominal backgrounds expected; b/c profiled; exact-zero invalid status; no MC-stat nuisance or shared-jet covariance",
            }
            try:
                fisher, direct, profiled, heavy_rank = profiled_information(
                    derivatives, expected
                )
            except RuntimeError as exc:
                reason = str(exc)
                expected_support_failures = (
                    "Negative Asimov expectation encountered in Fisher screen",
                    "Non-zero signal derivative has zero Asimov expectation",
                    "Negative profiled Fisher information",
                )
                if not reason.startswith(expected_support_failures):
                    raise RuntimeError(
                        f"Fisher screen failed for tagger={tagger}, pT={pt}, "
                        f"raw-GN2 threshold={threshold:g}: {reason}"
                    ) from exc
                row["screen_status"] = "invalid_expected_support"
                row["failure_reason"] = reason
                row.update({
                    "I_light_fixed_bc": "",
                    "I_light_profiled_bc": "",
                    "sigma_light_profiled_bc": "",
                    "profile_retention": "",
                    "heavy_fisher_rank": "",
                    "corr_b_c": "",
                    "information_gain_vs_inclusive": "",
                    "sigma_ratio_vs_inclusive": "",
                })
                rows.append(row)
                continue

            if not math.isfinite(direct) or direct < 0 or not math.isfinite(profiled) or profiled < 0:
                raise RuntimeError(
                    f"Invalid SFl information for {tagger}, pT={pt}, "
                    f"threshold={threshold:g}: direct={direct}, profiled={profiled}"
                )
            if fisher[0, 0] > 0 and fisher[1, 1] > 0:
                corr_b_c = float(
                    fisher[0, 1] / math.sqrt(fisher[0, 0] * fisher[1, 1])
                )
            else:
                corr_b_c = ""
            row.update({
                "I_light_fixed_bc": direct,
                "I_light_profiled_bc": profiled,
                "sigma_light_profiled_bc": (
                    "" if profiled == 0 else 1.0 / math.sqrt(profiled)
                ),
                "profile_retention": "" if direct == 0 else profiled / direct,
                "heavy_fisher_rank": heavy_rank,
                "corr_b_c": corr_b_c,
                "information_gain_vs_inclusive": profiled / inclusive_profiled,
                "sigma_ratio_vs_inclusive": (
                    "" if profiled == 0 else
                    math.sqrt(inclusive_profiled / profiled)
                ),
            })
            if profiled == 0:
                row["screen_status"] = "zero_profiled_light_information"
            rows.append(row)
        return rows
    finally:
        for reduced in reduced_by_sample.values():
            reduced.Delete()


def _variance_projection(reduced, axes, rank, flavour_code, threshold, category):
    histogram = _project(reduced, axes, rank, flavour_code, category, threshold)
    result = _hist_arrays(histogram)[1][1:-1]
    histogram.Delete()
    return result


def main() -> None:
    root_files, source_paths = _open_sources()
    rows = []
    try:
        for tagger in TAGGERS:
            for pt in PT_BINS:
                rows.extend(
                    _run_cell(tagger, pt, root_files, source_paths, PCBT_RANK["65"])
                )
    finally:
        for handle in root_files.values():
            handle.Close()

    if len(rows) != len(TAGGERS) * len(PT_BINS) * len(THRESHOLDS):
        raise RuntimeError(f"Unexpected threshold-scan row count: {len(rows)}")
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(
        f"Wrote {OUTPUT} ({len(rows)} rows; thresholds={','.join(f'{x:g}' for x in THRESHOLDS)}; "
        "all raw partitions closed in SumW and SumW2)"
    )


if __name__ == "__main__":
    main()
