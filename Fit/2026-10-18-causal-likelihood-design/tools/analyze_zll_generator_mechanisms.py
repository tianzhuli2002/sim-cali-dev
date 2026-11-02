#!/usr/bin/env python3
"""Audit Zll heavy-flavour population and PCBT score migration.

Run from Fit/ after sourcing setup.sh. The diagnostic reads only the isolated
campaign overlay and generated symmetric configs. Its direct-truth residuals
use the configured flavor templates and NF policy at the independently
recomputed truth values; they are source-level diagonal-Sumw2 screens, not a
profiled TREx fit.
"""

from __future__ import annotations

import ast
import csv
import math
import re
from collections import defaultdict
from pathlib import Path

import ROOT
import numpy as np


CAMPAIGN = Path(__file__).resolve().parents[1]
INPUTS = CAMPAIGN / "inputs/postprocess_16_10_symmetric/splitByPt"
FIT_STORAGE = Path("/data/leet/FF/campaign_outputs/sim_cali_fit_18_10_causal")
RESULTS = CAMPAIGN / "results"
DIRECT_TRUTH = RESULTS / "ZLL_DIRECT_TRUTH_CROSSCHECK.csv"
PT_BINS = ((20, 40), (40, 60), (60, 140), (140, 400))
NORMAL_INTERVALS = (
    ("100-90", "100", 1, "Anti"),
    ("90-85", "90", 2, "90"),
    ("85-77", "85", 3, "85"),
    ("77-70", "77", 4, "77"),
    ("70-65", "70", 5, "70"),
)
ALL_INTERVALS = (*NORMAL_INTERVALS, ("65-0", "65", 6, "65"))
CUMULATIVE_INTERVALS = {
    "90": ("90-85", "85-77", "77-70", "70-65", "65-0"),
    "85": ("85-77", "77-70", "70-65", "65-0"),
    "77": ("77-70", "70-65", "65-0"),
    "70": ("70-65", "65-0"),
    "65": ("65-0",),
    # The accepted light-tail reference deliberately uses this union.
    "65_fit_light_union": ("70-65", "65-0"),
}
FLAVOURS = ("b", "c", "l")
COMMON_SAMPLES = (
    "Zll_VBS",
    "Zll_W_jets_Sherpa",
    "Zll_ttbar",
    "Zll_ZZ",
    "Zll_WZ",
    "Zll_single_top",
)
PRIMARY = {
    "Sherpa": "Zll_Z_jets_Sherpa",
    "MadGraph": "Zll_Z_jets_MadGraph",
    "Powheg": "Zll_Z_jets_Powheg_Pythia",
}
GENERATORS = ("Sherpa", "MadGraph", "Powheg")
ALT_GENERATORS = ("MadGraph", "Powheg")
HIER3_CATEGORIES = ("RAW_HIGH", "RAW_LOW_C_HIGH", "RAW_LOW_C_LOW")
MASS_EDGES = (-1000.0, 0.0, 3000.0, 6000.0)
OUTPUT_NAMES = (
    "ZLL_BCL_COMPOSITION.csv",
    "ZLL_BCL_COUNTERFACTUAL.csv",
    "ZLL_EXCLUSIVE_CUMULATIVE_PCBT.csv",
    "ZLL_RESIDUAL_AT_TRUTH.csv",
)


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty diagnostic: {path}")
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite existing campaign product: {path}")
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def finite(value: float, *, context: str) -> float:
    value = float(value)
    if not math.isfinite(value):
        raise RuntimeError(f"Non-finite value in {context}: {value}")
    return value


def hist_bins(root_file, object_path: str, *, context: str) -> tuple[list[float], list[float]]:
    hist = root_file.Get(object_path)
    if not hist:
        raise RuntimeError(f"Missing exact ROOT histogram: {context}; object={object_path}")
    if not hist.InheritsFrom("TH1") or hist.GetDimension() != 1:
        raise TypeError(
            f"Wrong ROOT class/dimension in {context}: {object_path}, "
            f"class={hist.ClassName()}, dimension={hist.GetDimension()}"
        )
    if hist.GetSumw2N() <= 0:
        raise RuntimeError(f"Missing Sumw2 in {context}: {object_path}")
    axis = hist.GetXaxis()
    n_bins = int(hist.GetNbinsX())
    if n_bins not in (3, 25):
        raise RuntimeError(
            f"Unexpected mSV bin count in {context}: {object_path}, n={n_bins}"
        )
    for edge in MASS_EDGES:
        bin_index = int(axis.FindFixBin(edge))
        if not math.isclose(float(axis.GetBinLowEdge(bin_index)), edge, abs_tol=1e-10):
            raise RuntimeError(
                f"Requested mSV edge unavailable in {context}: file object={object_path}, "
                f"edge={edge}, found={axis.GetBinLowEdge(bin_index)}"
            )
    # TREx uses these exact bins: [-1000,0), [0,3000), [3000,6000).
    if n_bins == 3:
        ranges = ((1, 1), (2, 2), (3, 3))
    else:
        ranges = ((1, 1), (2, 13), (14, 25))
    values, variances = [], []
    for first, last in ranges:
        content = math.fsum(float(hist.GetBinContent(i)) for i in range(first, last + 1))
        variance = math.fsum(float(hist.GetBinError(i)) ** 2 for i in range(first, last + 1))
        if not math.isfinite(content) or not math.isfinite(variance) or variance < 0:
            raise RuntimeError(
                f"Invalid histogram bins in {context}: {object_path}, "
                f"content={content}, variance={variance}"
            )
        values.append(content)
        variances.append(variance)
    return values, variances


def add_vectors(left: list[float], right: list[float]) -> list[float]:
    return [a + b for a, b in zip(left, right, strict=True)]


def scale_vector(values: list[float], factor: float) -> list[float]:
    return [factor * value for value in values]


def make_hist_path(interval: str, flavour: str, low: int, high: int,
                   child: str | None = None) -> str:
    region = f"Zll_basic_final_GN2v01_passPCBTWP{interval}_{flavour}"
    child_token = f"_{child}" if child else ""
    return f"pTSplits/{region}/jet1_SV_mass_pt{low}to{high}{child_token}_{region}"


def make_hier3_path(category: str, flavour: str, low: int, high: int) -> str:
    return f"pTSplits/ZllCalibrationJoint65/jet1_SV_mass_pt{low}to{high}_{category}_{flavour}"


def sum_group(files: dict[str, object], samples: tuple[str, ...], object_path: str,
              *, context: str) -> tuple[list[float], list[float]]:
    values = [0.0, 0.0, 0.0]
    variances = [0.0, 0.0, 0.0]
    for sample in samples:
        sample_file = files[sample]
        y, v = hist_bins(sample_file, object_path, context=f"{context}, sample={sample}")
        values = add_vectors(values, y)
        variances = add_vectors(variances, v)
    return values, variances


def class_population(files: dict[str, object], samples: tuple[str, ...], low: int, high: int,
                     *, include_all_rank: bool = True) -> tuple[dict[str, float], dict[str, float]]:
    yields = {f: 0.0 for f in FLAVOURS}
    variances = {f: 0.0 for f in FLAVOURS}
    intervals = ALL_INTERVALS if include_all_rank else NORMAL_INTERVALS
    for _, wp, _, _ in intervals:
        for flavour in FLAVOURS:
            path = make_hist_path(wp, flavour, low, high)
            y, v = sum_group(files, samples, path, context=f"parent {wp}/{flavour}/{low}-{high}")
            yields[flavour] += math.fsum(y)
            variances[flavour] += math.fsum(v)
    # rank 65 is the accepted three-child HIER3 union, checked against the
    # exact inclusive PCBT65 parent below; do not add the parent twice.
    hier3_y = {f: 0.0 for f in FLAVOURS}
    hier3_v = {f: 0.0 for f in FLAVOURS}
    for category in HIER3_CATEGORIES:
        for flavour in FLAVOURS:
            y, v = sum_group(
                files, samples, make_hier3_path(category, flavour, low, high),
                context=f"HIER3 {category}/{flavour}/{low}-{high}",
            )
            hier3_y[flavour] += math.fsum(y)
            hier3_v[flavour] += math.fsum(v)
    for flavour in FLAVOURS:
        yields[flavour] -= math.fsum(
            sum_group(
                files, samples, make_hist_path("65", flavour, low, high),
                context=f"PCBT65 parent closure/{flavour}/{low}-{high}",
            )[0]
        )
        variances[flavour] -= math.fsum(
            sum_group(
                files, samples, make_hist_path("65", flavour, low, high),
                context=f"PCBT65 parent closure Sumw2/{flavour}/{low}-{high}",
            )[1]
        )
        yields[flavour] += hier3_y[flavour]
        variances[flavour] += hier3_v[flavour]
    return yields, variances


def validate_bcl_partition(file_by_sample: dict[str, object]) -> None:
    """Require the configured b/c/light projections to close the inclusive data path."""
    for sample, root_file in file_by_sample.items():
        for low, high in PT_BINS:
            for wp in ("100", "90", "85", "77", "70"):
                region = f"Zll_basic_final_GN2v01_passPCBTWP{wp}"
                for child in (None, "C_low_t0p90", "C_high_t0p90"):
                    token = f"_{child}" if child else ""
                    inclusive_path = f"pTSplits/{region}/jet1_SV_mass_pt{low}to{high}{token}_{region}"
                    total, total_v = hist_bins(
                        root_file, inclusive_path,
                        context=f"inclusive partition closure {sample}/{wp}/{child}/{low}-{high}",
                    )
                    pieces, pieces_v = [0.0] * 3, [0.0] * 3
                    for flavour in FLAVOURS:
                        y, v = hist_bins(
                            root_file, make_hist_path(wp, flavour, low, high, child),
                            context=f"class partition closure {sample}/{wp}/{child}/{flavour}/{low}-{high}",
                        )
                        pieces = add_vectors(pieces, y)
                        pieces_v = add_vectors(pieces_v, v)
                    check_closure(total, pieces,
                                  f"b/c/light content partition {sample}/{wp}/{child}/{low}-{high}")
                    check_closure(total_v, pieces_v,
                                  f"b/c/light Sumw2 partition {sample}/{wp}/{child}/{low}-{high}")
            for category in HIER3_CATEGORIES:
                inclusive_path = f"pTSplits/ZllCalibrationJoint65/jet1_SV_mass_pt{low}to{high}_{category}"
                total, total_v = hist_bins(
                    root_file, inclusive_path,
                    context=f"HIER3 inclusive partition closure {sample}/{category}/{low}-{high}",
                )
                pieces, pieces_v = [0.0] * 3, [0.0] * 3
                for flavour in FLAVOURS:
                    y, v = hist_bins(
                        root_file, make_hier3_path(category, flavour, low, high),
                        context=f"HIER3 class partition closure {sample}/{category}/{flavour}/{low}-{high}",
                    )
                    pieces = add_vectors(pieces, y)
                    pieces_v = add_vectors(pieces_v, v)
                check_closure(total, pieces,
                              f"HIER3 b/c/light content partition {sample}/{category}/{low}-{high}")
                check_closure(total_v, pieces_v,
                              f"HIER3 b/c/light Sumw2 partition {sample}/{category}/{low}-{high}")


def fraction_error(yields: dict[str, float], variances: dict[str, float], flavour: str) -> tuple[float, float]:
    total = math.fsum(yields.values())
    total_var = math.fsum(variances.values())
    if total <= 0 or not math.isfinite(total):
        raise RuntimeError(f"Invalid heavy-flavour population total: {yields}")
    value = yields[flavour] / total
    # Flavor categories are disjoint. Delta-method uncertainty for N_f/sum(N).
    other = total - yields[flavour]
    var = (other * other * variances[flavour]
           + yields[flavour] * yields[flavour] * (total_var - variances[flavour])) / total**4
    if var < 0 or not math.isfinite(var):
        raise RuntimeError(f"Invalid composition uncertainty: {flavour}, {var}")
    return value, math.sqrt(var)


def load_direct_truth() -> dict[tuple[str, str, str, int, int], float]:
    truth = {}
    with DIRECT_TRUTH.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            generator = {"MadGraph+Pythia8": "MadGraph", "Powheg+Pythia8": "Powheg"}.get(
                row["generator_alternative"]
            )
            if generator is None:
                continue
            wp = "65_union" if row["working_point"].startswith("65 union") else row["working_point"]
            key = (
                generator, row["flavour"], wp,
                int(row["pt_low_GeV"]), int(row["pt_high_GeV"]),
            )
            value = finite(float(row["independent_direct_truth_sf"]), context=f"direct truth {key}")
            if key in truth:
                raise RuntimeError(f"Duplicate direct-truth coordinate: {key}")
            truth[key] = value
    return truth


def expression_value(expression: str, values: dict[str, float], *, context: str) -> float:
    """Evaluate the arithmetic-only expression emitted for the AntiSF NF."""
    expression = expression.split(":", 1)[0].strip()
    tree = ast.parse(expression, mode="eval")

    def visit(node):
        if isinstance(node, ast.Expression):
            return visit(node.body)
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
            return float(node.value)
        if isinstance(node, ast.Name):
            if node.id not in values:
                raise RuntimeError(f"Unknown parameter {node.id} in {context}")
            return values[node.id]
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            value = visit(node.operand)
            return value if isinstance(node.op, ast.UAdd) else -value
        if isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Add, ast.Sub, ast.Mult, ast.Div)):
            left, right = visit(node.left), visit(node.right)
            if isinstance(node.op, ast.Add):
                return left + right
            if isinstance(node.op, ast.Sub):
                return left - right
            if isinstance(node.op, ast.Mult):
                return left * right
            return left / right
        raise RuntimeError(f"Unsupported operation in {context}: {ast.dump(node)}")

    result = finite(visit(tree), context=context)
    return result


def profile_zll_norms(observations: list[float], variances: list[float],
                      signals: dict[str, list[float]], *, context: str,
                      bounds: tuple[float, float] = (0.3, 2.0)) -> dict[str, float]:
    """Profile the three accepted per-flavour/per-pT Zll rate factors.

    This is a bounded weighted-least-squares profile with fixed diagonal
    Sumw2 weights at unit Norm_Zll. It is a source-level Fisher screen, not a
    replacement for TREx's Poisson and gamma-stat likelihood.
    """
    if not (len(observations) == len(variances) == len(signals["b"]) == len(signals["c"]) == len(signals["l"])):
        raise RuntimeError(f"Incompatible Norm_Zll profile vectors: {context}")
    names = list(FLAVOURS)
    design = np.asarray([signals[f] for f in names], dtype=float).T
    y = np.asarray(observations, dtype=float)
    var = np.asarray(variances, dtype=float)
    if np.any(~np.isfinite(design)) or np.any(~np.isfinite(y)) or np.any(~np.isfinite(var)) or np.any(var < 0):
        raise RuntimeError(f"Non-finite input in Norm_Zll profile: {context}")
    floor = np.finfo(float).tiny
    weights = 1.0 / np.maximum(var, floor)
    matrix = design.T @ (weights[:, None] * design)
    rhs = design.T @ (weights * y)
    lo, hi = bounds
    best = None
    # Enumerate free/lower/upper constraints for this three-parameter fit.
    import itertools
    for state in itertools.product(("free", "low", "high"), repeat=3):
        fixed = {i: lo if state[i] == "low" else hi
                 for i in range(3) if state[i] != "free"}
        free = [i for i in range(3) if state[i] == "free"]
        candidate = np.zeros(3, dtype=float)
        for i, value in fixed.items():
            candidate[i] = value
        if free:
            rhs_free = rhs[free].copy()
            if fixed:
                fixed_indices = list(fixed)
                rhs_free -= matrix[np.ix_(free, fixed_indices)] @ candidate[fixed_indices]
            submatrix = matrix[np.ix_(free, free)]
            try:
                candidate[free] = np.linalg.solve(submatrix, rhs_free)
            except np.linalg.LinAlgError:
                candidate[free] = np.linalg.lstsq(submatrix, rhs_free, rcond=None)[0]
            if np.any(candidate[free] < lo - 1e-10) or np.any(candidate[free] > hi + 1e-10):
                continue
        residual = y - design @ candidate
        objective = float(np.sum(weights * residual * residual))
        if best is None or objective < best[0]:
            best = (objective, candidate.copy())
    if best is None:
        raise RuntimeError(f"No bounded Norm_Zll profile solution: {context}")
    return {name: float(value) for name, value in zip(names, best[1], strict=True)}


def parse_antisf_expressions(generator: str, start: str = "0p75") -> dict[tuple[str, int, int], str]:
    fit_id = f"zll_causal_sherpa_{generator.lower()}_cvslall_hier3_sf65_start_{start}"
    config = FIT_STORAGE / fit_id / "trex/configs" / f"config_SIM_CAL_GN2v01_PCBT_HyPER_{fit_id}.config"
    if not config.is_file():
        raise FileNotFoundError(config)
    result = {}
    current = None
    for line in config.read_text(encoding="utf-8").splitlines():
        if line.startswith("NormFactor: "):
            current = line.split(":", 1)[1].strip()
        elif current and line.strip().startswith("Expression:") and current.startswith("AntiSF"):
            match = re.fullmatch(r"AntiSF([bcl])_(\d+)_(\d+)", current)
            if not match:
                raise RuntimeError(f"Unexpected AntiSF parameter name in {config}: {current}")
            result[(match.group(1), int(match.group(2)), int(match.group(3)))] = line.split(":", 1)[1].strip()
        elif line.startswith("NormFactor: "):
            current = None
    expected = {(f, lo, hi) for f in FLAVOURS for lo, hi in PT_BINS}
    if set(result) != expected:
        raise RuntimeError(f"AntiSF expressions incomplete in {config}: missing={expected-set(result)}")
    return result


def truth_sf(truth: dict, generator: str, flavour: str, wp: str,
             low: int, high: int) -> float:
    label = "65_union" if flavour == "l" and wp == "65" else wp
    key = (generator, flavour, label, low, high)
    if key not in truth:
        raise RuntimeError(f"Missing exact direct-truth scale factor: {key}")
    return truth[key]


def extract_group_vectors(files: dict[str, object], samples: tuple[str, ...],
                          region_kind: str, wp: str, category: str | None,
                          flavour: str, low: int, high: int) -> tuple[list[float], list[float]]:
    if region_kind == "normal":
        child = None if category in (None, "ALL") else category
        return sum_group(
            files, samples, make_hist_path(wp, flavour, low, high, child),
            context=f"normal {wp}/{category}/{flavour}/{low}-{high}",
        )
    return sum_group(
        files, samples, make_hier3_path(category, flavour, low, high),
        context=f"HIER3 {category}/{flavour}/{low}-{high}",
    )


def make_direct_truth_vectors(files_by_generator: dict[str, dict[str, object]],
                              truth: dict) -> tuple[list[dict], list[dict], list[dict]]:
    composition_rows = []
    residual_rows = []
    counterfactual_rows = []
    parent_fractions = {}
    anti_sf = {}
    vectors_by_gen = {}

    for generator in GENERATORS:
        files = files_by_generator[generator]
        for low, high in PT_BINS:
            for scope, samples in (("primary_zjets", (PRIMARY[generator],)),
                                   ("configured_primary_plus_common_backgrounds", (PRIMARY[generator], *COMMON_SAMPLES))):
                # Inclusive pT populations before PCBT/CvsL partitioning are
                # reconstructed by summing the six exclusive rank categories.
                for stage, wp, child in [("normal_wp_parent", wp, "ALL")
                                         for _, wp, _, _ in ALL_INTERVALS[:-1]]:
                    per_flavour = {}
                    per_variance = {}
                    for flavour in FLAVOURS:
                        y, v = extract_group_vectors(files, samples, "normal", wp, None,
                                                     flavour, low, high)
                        per_flavour[flavour] = math.fsum(y)
                        per_variance[flavour] = math.fsum(v)
                    total = math.fsum(per_flavour.values())
                    for flavour in FLAVOURS:
                        frac, err = fraction_error(per_flavour, per_variance, flavour)
                        composition_rows.append({
                            "generator": generator, "population_scope": scope,
                            "stage": stage, "pcbt_interval": next(label for label, x, _, _ in NORMAL_INTERVALS if x == wp),
                            "working_point_label": wp, "pt_low_GeV": low, "pt_high_GeV": high,
                            "cvs_child": child, "truth_flavour": flavour,
                            "yield_sumw": per_flavour[flavour], "yield_sumw2": per_variance[flavour],
                            "total_bcl_sumw": total, "fraction": frac, "fraction_error": err,
                            "selection_note": "exclusive PCBT interval; child-inclusive CvsLight parent",
                        })
                    for child in ("C_low_t0p90", "C_high_t0p90"):
                        per_flavour = {}
                        per_variance = {}
                        for flavour in FLAVOURS:
                            y, v = extract_group_vectors(files, samples, "normal", wp, child,
                                                         flavour, low, high)
                            per_flavour[flavour] = math.fsum(y)
                            per_variance[flavour] = math.fsum(v)
                        total = math.fsum(per_flavour.values())
                        for flavour in FLAVOURS:
                            frac, err = fraction_error(per_flavour, per_variance, flavour)
                            composition_rows.append({
                                "generator": generator, "population_scope": scope,
                                "stage": "normal_wp_cvs_child",
                                "pcbt_interval": next(label for label, x, _, _ in NORMAL_INTERVALS if x == wp),
                                "working_point_label": wp, "pt_low_GeV": low, "pt_high_GeV": high,
                                "cvs_child": child, "truth_flavour": flavour,
                                "yield_sumw": per_flavour[flavour], "yield_sumw2": per_variance[flavour],
                                "total_bcl_sumw": total, "fraction": frac, "fraction_error": err,
                                "selection_note": "exclusive PCBT interval after CvsLight child selection",
                            })

                # HIER3's three categories are the exact fitted subdivision of
                # the 65-0 parent. Include their sum as the pre-child parent.
                for child in ("HIER3_PARENT_SUM", *HIER3_CATEGORIES):
                    per_flavour = {f: 0.0 for f in FLAVOURS}
                    per_variance = {f: 0.0 for f in FLAVOURS}
                    for flavour in FLAVOURS:
                        cats = HIER3_CATEGORIES if child == "HIER3_PARENT_SUM" else (child,)
                        for cat in cats:
                            y, v = extract_group_vectors(files, samples, "hier3", "65", cat,
                                                         flavour, low, high)
                            per_flavour[flavour] += math.fsum(y)
                            per_variance[flavour] += math.fsum(v)
                    total = math.fsum(per_flavour.values())
                    for flavour in FLAVOURS:
                        frac, err = fraction_error(per_flavour, per_variance, flavour)
                        composition_rows.append({
                            "generator": generator, "population_scope": scope,
                            "stage": "hier3_65_0_parent" if child == "HIER3_PARENT_SUM" else "hier3_65_0_child",
                            "pcbt_interval": "65-0", "working_point_label": "65",
                            "pt_low_GeV": low, "pt_high_GeV": high, "cvs_child": child,
                            "truth_flavour": flavour, "yield_sumw": per_flavour[flavour],
                            "yield_sumw2": per_variance[flavour], "total_bcl_sumw": total,
                            "fraction": frac, "fraction_error": err,
                            "selection_note": "sum of three mutually exclusive HIER3 categories" if child == "HIER3_PARENT_SUM" else "fitted HIER3 child",
                        })

                all_rank_y, all_rank_v = class_population(files, samples, low, high)
                for flavour in FLAVOURS:
                    frac, err = fraction_error(all_rank_y, all_rank_v, flavour)
                    composition_rows.append({
                        "generator": generator, "population_scope": scope,
                        "stage": "selected_parent_all_rank_union",
                        "pcbt_interval": "100-0", "working_point_label": "all_rank_union",
                        "pt_low_GeV": low, "pt_high_GeV": high,
                        "cvs_child": "ALL", "truth_flavour": flavour,
                        "yield_sumw": all_rank_y[flavour], "yield_sumw2": all_rank_v[flavour],
                        "total_bcl_sumw": math.fsum(all_rank_y.values()),
                        "fraction": frac, "fraction_error": err,
                        "selection_note": "sum of exclusive PCBT ranks 100-90 through 70-65 plus the three HIER3 65-0 children",
                    })

            # Check normal CvsLight children are an exact partition for every
            # stored flavor and tag interval in both configured populations.
            for samples in ((PRIMARY[generator],), (PRIMARY[generator], *COMMON_SAMPLES)):
                for _, wp, _, _ in NORMAL_INTERVALS:
                    for flavour in FLAVOURS:
                        parent_y, parent_v = extract_group_vectors(files, samples, "normal", wp, None,
                                                                   flavour, low, high)
                        low_y, low_v = extract_group_vectors(files, samples, "normal", wp, "C_low_t0p90",
                                                             flavour, low, high)
                        high_y, high_v = extract_group_vectors(files, samples, "normal", wp, "C_high_t0p90",
                                                               flavour, low, high)
                        check_closure(parent_y, add_vectors(low_y, high_y),
                                      f"CvsLight content {generator}/{wp}/{flavour}/{low}-{high}")
                        check_closure(parent_v, add_vectors(low_v, high_v),
                                      f"CvsLight Sumw2 {generator}/{wp}/{flavour}/{low}-{high}")
                for flavour in FLAVOURS:
                    parent_y, parent_v = extract_group_vectors(files, samples, "normal", "65", None,
                                                               flavour, low, high)
                    child_y = [0.0, 0.0, 0.0]
                    child_v = [0.0, 0.0, 0.0]
                    for cat in HIER3_CATEGORIES:
                        y, v = extract_group_vectors(files, samples, "hier3", "65", cat,
                                                     flavour, low, high)
                        child_y = add_vectors(child_y, y)
                        child_v = add_vectors(child_v, v)
                    check_closure(parent_y, child_y,
                                  f"HIER3 content {generator}/{flavour}/{low}-{high}")
                    check_closure(parent_v, child_v,
                                  f"HIER3 Sumw2 {generator}/{flavour}/{low}-{high}")

    # Direct-truth transfer projections and likelihood templates use the full
    # configured primary plus common-background sample composition.
    for generator in GENERATORS:
        files = files_by_generator[generator]
        for low, high in PT_BINS:
            nom_parent, _ = class_population(files_by_generator["Sherpa"],
                                             (PRIMARY["Sherpa"], *COMMON_SAMPLES), low, high)
            alt_parent, _ = class_population(files, (PRIMARY[generator], *COMMON_SAMPLES), low, high)
            norm = math.fsum(nom_parent.values())
            alt_total = math.fsum(alt_parent.values())
            if norm <= 0 or alt_total <= 0:
                raise RuntimeError(f"Invalid all-rank parent population for {generator}/{low}-{high}")
            parent_fractions[(generator, low, high)] = {
                f: nom_parent[f] / norm for f in FLAVOURS
            }
            for flavour in FLAVOURS:
                parent_fractions[(generator, low, high)][f"alt_{flavour}"] = (
                    alt_parent[flavour] / alt_total
                )

    # Read each generated config's exact complement expression, substituting
    # independently recomputed direct truth SF values.
    for generator in ALT_GENERATORS:
        expressions = parse_antisf_expressions(generator)
        for low, high in PT_BINS:
            for flavour in FLAVOURS:
                values = {
                    f"SF{flavour}_pcbt{wp}_{low}_{high}": truth_sf(
                        truth, generator, flavour, wp, low, high
                    )
                    for wp in ("90", "85", "77", "70", "65")
                }
                anti_sf[(generator, flavour, low, high)] = expression_value(
                    expressions[(flavour, low, high)], values,
                    context=f"AntiSF{flavour} {generator}/{low}-{high}",
                )

    # Build class-separated template components for the exact fit regions.
    # Their sum is the unlabelled pseudo-data bin. The only rate directions
    # profiled below are the configured Norm_Zll_{b,c,l}_pT parameters.
    component_rows = []
    for generator in ALT_GENERATORS:
        alt_files = files_by_generator[generator]
        nom_files = files_by_generator["Sherpa"]
        alt_samples = (PRIMARY[generator], *COMMON_SAMPLES)
        nom_samples = (PRIMARY["Sherpa"], *COMMON_SAMPLES)
        for low, high in PT_BINS:
            region_defs = []
            for interval, wp, rank, parameter_wp in NORMAL_INTERVALS:
                for child in ("C_low_t0p90", "C_high_t0p90"):
                    region_defs.append(("normal", interval, wp, parameter_wp, child))
            for category in HIER3_CATEGORIES:
                region_defs.append(("hier3", "65-0", "65", "65", category))

            for kind, interval, wp, parameter_wp, category in region_defs:
                for bin_i in range(3):
                    for flavour in FLAVOURS:
                        alt_y, alt_v = extract_group_vectors(
                            alt_files, alt_samples, kind, wp, category, flavour, low, high
                        )
                        nom_y, nom_v = extract_group_vectors(
                            nom_files, nom_samples, kind, wp, category, flavour, low, high
                        )
                        sf = (anti_sf[(generator, flavour, low, high)] if parameter_wp == "Anti"
                              else truth_sf(truth, generator, flavour, parameter_wp, low, high))
                        component_rows.append({
                            "generator": generator, "region_kind": kind,
                            "pcbt_interval": interval, "pcbt_parameter": parameter_wp,
                            "pt_low_GeV": low, "pt_high_GeV": high,
                            "child": category,
                            "mass_bin": ("-1000_0", "0_3000", "3000_6000")[bin_i],
                            "bin_index": bin_i, "truth_flavour": flavour,
                            "alternative_sumw": alt_y[bin_i], "alternative_sumw2": alt_v[bin_i],
                            "nominal_sumw": nom_y[bin_i], "nominal_sumw2": nom_v[bin_i],
                            "applied_direct_truth_sf": sf,
                            "direct_truth_template": sf * nom_y[bin_i],
                            "direct_truth_template_sumw2": sf * sf * nom_v[bin_i],
                        })

    # Profile the model's three per-flavor rate factors jointly because the
    # observed data are unlabelled and see only the summed b/c/light template.
    profiled_norms = {}
    counterfactual_norms = {}
    for generator in ALT_GENERATORS:
        for low, high in PT_BINS:
            group = [r for r in component_rows if r["generator"] == generator
                     and r["pt_low_GeV"] == low and r["pt_high_GeV"] == high]
            bin_keys = sorted({(r["region_kind"], r["pcbt_interval"], r["child"], r["mass_bin"])
                               for r in group})
            observations, variances = [], []
            signals = {f: [] for f in FLAVOURS}
            for key in bin_keys:
                entries = [r for r in group if (r["region_kind"], r["pcbt_interval"], r["child"], r["mass_bin"]) == key]
                if len(entries) != 3:
                    raise RuntimeError(f"Incomplete b/c/light fit bin: {generator}/{low}-{high}/{key}")
                observations.append(math.fsum(r["alternative_sumw"] for r in entries))
                var_data = math.fsum(r["alternative_sumw2"] for r in entries)
                var_model = math.fsum(r["direct_truth_template_sumw2"] for r in entries)
                variances.append(var_data + var_model)
                by_flavour = {r["truth_flavour"]: r for r in entries}
                for flavour in FLAVOURS:
                    signals[flavour].append(by_flavour[flavour]["direct_truth_template"])
            profile = profile_zll_norms(observations, variances, signals,
                                        context=f"{generator}/{low}-{high}")
            profiled_norms[(generator, low, high)] = profile

    # At direct truth, report both the flavor-resolved truth components and
    # the observable total for every fitted region and mSV bin.
    total_rows = {}
    residual_rows = []
    for row in component_rows:
        generator = row["generator"]
        low, high = row["pt_low_GeV"], row["pt_high_GeV"]
        flavour = row["truth_flavour"]
        norm = profiled_norms[(generator, low, high)][flavour]
        model = norm * row["direct_truth_template"]
        model_var = norm * norm * row["direct_truth_template_sumw2"]
        residual = row["alternative_sumw"] - model
        sigma = math.sqrt(row["alternative_sumw2"] + model_var)
        region_key = (generator, row["region_kind"], row["pcbt_interval"],
                      row["pcbt_parameter"], low, high, row["child"], row["mass_bin"])
        total = total_rows.setdefault(region_key, {
            "alternative_sumw": 0.0, "alternative_sumw2": 0.0,
            "nominal_sumw": 0.0, "nominal_sumw2": 0.0,
            "model_sumw_at_truth": 0.0, "model_sumw2_at_truth": 0.0,
            "residual_alt_minus_truth_model": 0.0,
        })
        total["alternative_sumw"] += row["alternative_sumw"]
        total["alternative_sumw2"] += row["alternative_sumw2"]
        total["nominal_sumw"] += row["nominal_sumw"]
        total["nominal_sumw2"] += row["nominal_sumw2"]
        total["model_sumw_at_truth"] += model
        total["model_sumw2_at_truth"] += model_var
        total["residual_alt_minus_truth_model"] += residual
        residual_rows.append({
            "generator": generator, "region_kind": row["region_kind"],
            "pcbt_interval": row["pcbt_interval"], "pcbt_parameter": row["pcbt_parameter"],
            "pt_low_GeV": low, "pt_high_GeV": high, "child": row["child"],
            "truth_flavour": flavour, "mass_bin": row["mass_bin"],
            "alternative_sumw": row["alternative_sumw"], "alternative_sumw2": row["alternative_sumw2"],
            "nominal_sumw": row["nominal_sumw"], "nominal_sumw2": row["nominal_sumw2"],
            "applied_direct_truth_sf": row["applied_direct_truth_sf"],
            "profiled_Norm_Zll": norm, "model_sumw_at_truth": model,
            "model_sumw2_at_truth": model_var,
            "residual_alt_minus_truth_model": residual,
            "residual_sigma_diagonal_sumw2": sigma,
            "normalized_residual": residual / sigma if sigma > 0 else math.nan,
            "normalization_policy": "direct truth SFb/SFc/SFl plus joint bounded profile of accepted Norm_Zll_b/c/l per pT",
        })
    for region_key, total in total_rows.items():
        generator, kind, interval, parameter_wp, low, high, child, mass_bin = region_key
        sigma = math.sqrt(total["alternative_sumw2"] + total["model_sumw2_at_truth"])
        residual = total["residual_alt_minus_truth_model"]
        residual_rows.append({
            "generator": generator, "region_kind": kind, "pcbt_interval": interval,
            "pcbt_parameter": parameter_wp, "pt_low_GeV": low, "pt_high_GeV": high,
            "child": child, "truth_flavour": "b+c+light", "mass_bin": mass_bin,
            "alternative_sumw": total["alternative_sumw"],
            "alternative_sumw2": total["alternative_sumw2"],
            "nominal_sumw": total["nominal_sumw"], "nominal_sumw2": total["nominal_sumw2"],
            "applied_direct_truth_sf": "flavor-specific; see component rows",
            "profiled_Norm_Zll": "joint b/c/light profile; see campaign counterfactual table",
            "model_sumw_at_truth": total["model_sumw_at_truth"],
            "model_sumw2_at_truth": total["model_sumw2_at_truth"],
            "residual_alt_minus_truth_model": residual,
            "residual_sigma_diagonal_sumw2": sigma,
            "normalized_residual": residual / sigma if sigma > 0 else math.nan,
            "normalization_policy": "observable total; diagonal Sumw2, shared-background covariance and gamma-stat profiling omitted",
        })

    # Counterfactual parent-population reweighting. Reprofile the same
    # accepted Norm_Zll factors after matching the b/c/light parent fractions.
    for generator in ALT_GENERATORS:
        for low, high in PT_BINS:
            group = [r for r in component_rows if r["generator"] == generator
                     and r["pt_low_GeV"] == low and r["pt_high_GeV"] == high]
            fractions = parent_fractions[(generator, low, high)]
            scales = {f: fractions[f] / fractions[f"alt_{f}"] for f in FLAVOURS}
            bin_keys = sorted({(r["region_kind"], r["pcbt_interval"], r["child"], r["mass_bin"])
                               for r in group})
            obs_base, var_base, obs_cf, var_cf = [], [], [], []
            signals = {f: [] for f in FLAVOURS}
            for key in bin_keys:
                entries = [r for r in group if (r["region_kind"], r["pcbt_interval"], r["child"], r["mass_bin"]) == key]
                by_flavour = {r["truth_flavour"]: r for r in entries}
                if set(by_flavour) != set(FLAVOURS):
                    raise RuntimeError(f"Incomplete counterfactual classes: {generator}/{low}-{high}/{key}")
                obs_base.append(math.fsum(by_flavour[f]["alternative_sumw"] for f in FLAVOURS))
                var_base.append(math.fsum(
                    by_flavour[f]["alternative_sumw2"] + by_flavour[f]["direct_truth_template_sumw2"]
                    for f in FLAVOURS
                ))
                obs_cf.append(math.fsum(
                    scales[f] * by_flavour[f]["alternative_sumw"] for f in FLAVOURS
                ))
                var_cf.append(math.fsum(
                    scales[f] ** 2 * by_flavour[f]["alternative_sumw2"]
                    + by_flavour[f]["direct_truth_template_sumw2"] for f in FLAVOURS
                ))
                for f in FLAVOURS:
                    signals[f].append(by_flavour[f]["direct_truth_template"])
            z_base = profiled_norms[(generator, low, high)]
            z_cf = profile_zll_norms(obs_cf, var_cf, signals,
                                     context=f"composition-matched {generator}/{low}-{high}")
            counterfactual_norms[(generator, low, high)] = z_cf
            chi_base_unit = chi_base_profile = chi_cf_unit = chi_cf_profile = 0.0
            for i, key in enumerate(bin_keys):
                entries = [r for r in group if (r["region_kind"], r["pcbt_interval"], r["child"], r["mass_bin"]) == key]
                by_flavour = {r["truth_flavour"]: r for r in entries}
                pred_unit = math.fsum(signals[f][i] for f in FLAVOURS)
                pred_base = math.fsum(z_base[f] * signals[f][i] for f in FLAVOURS)
                pred_cf = math.fsum(z_cf[f] * signals[f][i] for f in FLAVOURS)
                chi_base_unit += (obs_base[i] - pred_unit) ** 2 / max(var_base[i], np.finfo(float).tiny)
                chi_base_profile += (obs_base[i] - pred_base) ** 2 / max(var_base[i], np.finfo(float).tiny)
                chi_cf_unit += (obs_cf[i] - pred_unit) ** 2 / max(var_cf[i], np.finfo(float).tiny)
                chi_cf_profile += (obs_cf[i] - pred_cf) ** 2 / max(var_cf[i], np.finfo(float).tiny)
            fractions_sherpa = {f: fractions[f] for f in FLAVOURS}
            counterfactual_rows.append({
                "generator": generator, "pt_low_GeV": low, "pt_high_GeV": high,
                "baseline_direct_truth_chi2_NormZll1": chi_base_unit,
                "baseline_direct_truth_chi2_profiled": chi_base_profile,
                "composition_matched_chi2_NormZll1": chi_cf_unit,
                "composition_matched_chi2_profiled": chi_cf_profile,
                "fraction_chi2_removed_after_profile": (chi_base_profile - chi_cf_profile) / chi_base_profile if chi_base_profile > 0 else math.nan,
                "nominal_parent_fraction_b": fractions_sherpa["b"],
                "nominal_parent_fraction_c": fractions_sherpa["c"],
                "nominal_parent_fraction_l": fractions_sherpa["l"],
                "alternative_parent_fraction_b": fractions["alt_b"],
                "alternative_parent_fraction_c": fractions["alt_c"],
                "alternative_parent_fraction_l": fractions["alt_l"],
                "alternative_population_scale_b": scales["b"],
                "alternative_population_scale_c": scales["c"],
                "alternative_population_scale_l": scales["l"],
                "profiled_Norm_Zll_b": z_base["b"], "profiled_Norm_Zll_c": z_base["c"],
                "profiled_Norm_Zll_l": z_base["l"],
                "counterfactual_profiled_Norm_Zll_b": z_cf["b"],
                "counterfactual_profiled_Norm_Zll_c": z_cf["c"],
                "counterfactual_profiled_Norm_Zll_l": z_cf["l"],
                "fit_bin_count": len(bin_keys),
                "scope": "52 fitted regions x 3 mSV bins; direct truth SF fixed; only bounded Norm_Zll_b/c/l profiled with fixed diagonal Sumw2 weights",
            })

    return composition_rows, residual_rows, counterfactual_rows

    return composition_rows, residual_rows, counterfactual_rows


def check_closure(reference: list[float], split: list[float], context: str) -> None:
    for index, (left, right) in enumerate(zip(reference, split, strict=True)):
        tolerance = 1e-9 * max(1.0, abs(left), abs(right))
        if abs(left - right) > tolerance:
            raise RuntimeError(
                f"Split closure failure: {context}, bin={index}, parent={left}, split_sum={right}, tol={tolerance}"
            )


def make_exclusive_cumulative(files_by_generator: dict[str, dict[str, object]]) -> list[dict]:
    rows = []
    for generator in GENERATORS:
        files = files_by_generator[generator]
        samples = (PRIMARY[generator], *COMMON_SAMPLES)
        nominal_files = files_by_generator["Sherpa"]
        nominal_samples = (PRIMARY["Sherpa"], *COMMON_SAMPLES)
        for low, high in PT_BINS:
            for flavour in FLAVOURS:
                yields = {}
                variances = {}
                nom_yields = {}
                nom_variances = {}
                for label, wp, _, _ in ALL_INTERVALS:
                    y, v = extract_group_vectors(files, samples, "normal", wp, None,
                                                 flavour, low, high)
                    ny, nv = extract_group_vectors(nominal_files, nominal_samples, "normal", wp, None,
                                                   flavour, low, high)
                    yields[label], variances[label] = math.fsum(y), math.fsum(v)
                    nom_yields[label], nom_variances[label] = math.fsum(ny), math.fsum(nv)
                total = math.fsum(yields.values())
                total_v = math.fsum(variances.values())
                nominal_total = math.fsum(nom_yields.values())
                nominal_total_v = math.fsum(nom_variances.values())
                for label, _, rank, _ in ALL_INTERVALS:
                    alt_eff = yields[label] / total
                    nom_eff = nom_yields[label] / nominal_total
                    alt_fail = total - yields[label]
                    alt_fail_v = total_v - variances[label]
                    nom_fail = nominal_total - nom_yields[label]
                    nom_fail_v = nominal_total_v - nom_variances[label]
                    alt_err = math.sqrt(
                        (alt_fail**2 * variances[label] + yields[label]**2 * alt_fail_v) / total**4
                    )
                    nom_err = math.sqrt(
                        (nom_fail**2 * nom_variances[label] + nom_yields[label]**2 * nom_fail_v) / nominal_total**4
                    )
                    rows.append({
                        "generator": generator, "comparison": f"{generator}/Sherpa",
                        "truth_flavour": flavour, "pT_low_GeV": low, "pT_high_GeV": high,
                        "transfer_kind": "exclusive_interval", "working_point": label,
                        "interval_union": label, "alternative_efficiency": alt_eff,
                        "alternative_efficiency_error": alt_err,
                        "nominal_efficiency": nom_eff, "nominal_efficiency_error": nom_err,
                        "alternative_over_nominal_transfer": alt_eff / nom_eff if nom_eff else math.nan,
                        "transfer_error_independent_MC": math.hypot(alt_err / nom_eff,
                                                                      alt_eff * nom_err / nom_eff**2) if nom_eff else math.nan,
                        "alternative_yield": yields[label], "nominal_yield": nom_yields[label],
                        "fit_truth_reference_semantics": "exclusive PCBT rank bin",
                    })
                for wp, labels in CUMULATIVE_INTERVALS.items():
                    if wp == "65_fit_light_union" and flavour != "l":
                        continue
                    alt_num = math.fsum(yields[label] for label in labels)
                    alt_num_v = math.fsum(variances[label] for label in labels)
                    nom_num = math.fsum(nom_yields[label] for label in labels)
                    nom_num_v = math.fsum(nom_variances[label] for label in labels)
                    alt_fail, nom_fail = total - alt_num, nominal_total - nom_num
                    alt_fail_v, nom_fail_v = total_v - alt_num_v, nominal_total_v - nom_num_v
                    alt_eff, nom_eff = alt_num / total, nom_num / nominal_total
                    alt_err = math.sqrt((alt_fail**2 * alt_num_v + alt_num**2 * alt_fail_v) / total**4)
                    nom_err = math.sqrt((nom_fail**2 * nom_num_v + nom_num**2 * nom_fail_v) / nominal_total**4)
                    rows.append({
                        "generator": generator, "comparison": f"{generator}/Sherpa",
                        "truth_flavour": flavour, "pT_low_GeV": low, "pT_high_GeV": high,
                        "transfer_kind": "cumulative_physical_WP" if wp != "65_fit_light_union" else "fit_SFl65_union",
                        "working_point": wp, "interval_union": "+".join(labels),
                        "alternative_efficiency": alt_eff, "alternative_efficiency_error": alt_err,
                        "nominal_efficiency": nom_eff, "nominal_efficiency_error": nom_err,
                        "alternative_over_nominal_transfer": alt_eff / nom_eff if nom_eff else math.nan,
                        "transfer_error_independent_MC": math.hypot(alt_err / nom_eff,
                                                                      alt_eff * nom_err / nom_eff**2) if nom_eff else math.nan,
                        "alternative_yield": alt_num, "nominal_yield": nom_num,
                        "fit_truth_reference_semantics": "physical cumulative rank union; SFl65 row separately uses exact 70+65 union",
                    })
    return rows


def main() -> None:
    ROOT.gROOT.SetBatch(True)
    for name in OUTPUT_NAMES:
        if (RESULTS / name).exists():
            raise FileExistsError(f"Refusing to overwrite existing campaign result: {RESULTS / name}")
    files_by_generator = {}
    opened = []
    try:
        sample_names = set(COMMON_SAMPLES) | set(PRIMARY.values())
        for sample in sorted(sample_names):
            path = INPUTS / f"{sample}_run3.root"
            if not path.is_file():
                raise FileNotFoundError(f"Required campaign ROOT input is missing: {path}")
            root_file = ROOT.TFile.Open(str(path), "READ")
            if not root_file or root_file.IsZombie():
                raise RuntimeError(f"Cannot open ROOT input: {path}")
            opened.append(root_file)
        file_by_sample = {sample: root_file for sample, root_file in zip(sorted(sample_names), opened, strict=True)}
        validate_bcl_partition(file_by_sample)
        for generator in GENERATORS:
            files_by_generator[generator] = file_by_sample
        truth = load_direct_truth()
        composition, residuals, counterfactual = make_direct_truth_vectors(files_by_generator, truth)
        exclusive = make_exclusive_cumulative(files_by_generator)
        write_csv(RESULTS / "ZLL_BCL_COMPOSITION.csv", composition)
        write_csv(RESULTS / "ZLL_RESIDUAL_AT_TRUTH.csv", residuals)
        write_csv(RESULTS / "ZLL_BCL_COUNTERFACTUAL.csv", counterfactual)
        write_csv(RESULTS / "ZLL_EXCLUSIVE_CUMULATIVE_PCBT.csv", exclusive)
    finally:
        for root_file in opened:
            root_file.Close()
    print(
        "Wrote ZLL_BCL_COMPOSITION.csv, ZLL_BCL_COUNTERFACTUAL.csv, "
        "ZLL_EXCLUSIVE_CUMULATIVE_PCBT.csv, and ZLL_RESIDUAL_AT_TRUTH.csv"
    )


if __name__ == "__main__":
    main()
