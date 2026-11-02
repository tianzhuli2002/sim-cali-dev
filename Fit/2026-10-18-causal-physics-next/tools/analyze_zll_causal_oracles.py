#!/usr/bin/env python3
"""Run source-level Zll parent, child-migration, and conditional-shape oracles.

The calculation uses the exact fit-facing GN2v01 ROOT inputs and three fitted
mSV bins.  Only the alternative primary Z+jets source is transformed; common
backgrounds and the nominal Sherpa fit templates are retained.  Norm_Zll
factors are profiled as in the existing diagonal-Sumw2 source screen.  This is
an oracle study, not an exact TREx fit or a promoted likelihood nuisance.
"""

from __future__ import annotations

import csv
import ast
import math
import re
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import ROOT


CAMPAIGN = Path(__file__).resolve().parents[1]
REPO = CAMPAIGN.parents[1]
INPUTS = CAMPAIGN / "inputs/powheg_relineaged"
RESULTS = CAMPAIGN / "results"
TRUTH_CSV = REPO / "Fit/2026-10-18-causal-likelihood-design/results/ZLL_DIRECT_TRUTH_CROSSCHECK.csv"
INFLUENCE_TOOLS = REPO / "Fit/2026-10-18-causal-physics-next/tools"
sys.path.insert(0, str(INFLUENCE_TOOLS))
import analyze_zll_sf_influence as influence  # noqa: E402


FLAVOURS = ("b", "c", "l")
GENERATORS = ("MadGraph", "Powheg")
PT_BINS = ((20, 40), (40, 60), (60, 140), (140, 400))
NORMAL = (
    ("100-90", "100", "Anti"),
    ("90-85", "90", "90"),
    ("85-77", "85", "85"),
    ("77-70", "77", "77"),
    ("70-65", "70", "70"),
)
HIER3 = ("RAW_HIGH", "RAW_LOW_C_HIGH", "RAW_LOW_C_LOW")
COMMON = (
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
MASS_BINS = ((1, 1), (2, 13), (14, 25))
MASS_LABELS = ("-1000_0", "0_3000", "3000_6000")
ORACLES = ("baseline", "Z0_parent_flavour", "Z1_child_migration", "Z2_conditional_msv", "Z1_plus_Z2")
MIN_RATIO_SUPPORT = 1e-12


@dataclass(frozen=True)
class Region:
    kind: str
    interval: str
    wp: str
    parameter: str
    child: str
    parent_key: tuple[str, str]

    @property
    def key(self) -> tuple[str, str, str, str, str]:
        return (self.kind, self.interval, self.wp, self.parameter, self.child)


def build_regions() -> list[Region]:
    rows: list[Region] = []
    for interval, wp, parameter in NORMAL:
        for child in ("C_low_t0p90", "C_high_t0p90"):
            rows.append(Region("normal", interval, wp, parameter, child, ("normal", wp)))
    for child in HIER3:
        rows.append(Region("hier3", "65-0", "65", "65", child, ("hier3", "65")))
    return rows


REGIONS = build_regions()


def hist_path(region: Region, flavour: str, low: int, high: int) -> str:
    if region.kind == "normal":
        name = f"Zll_basic_final_GN2v01_passPCBTWP{region.wp}_{flavour}"
        return f"pTSplits/{name}/jet1_SV_mass_pt{low}to{high}_{region.child}_{name}"
    return (
        "pTSplits/ZllCalibrationJoint65/"
        f"jet1_SV_mass_pt{low}to{high}_{region.child}_{flavour}"
    )


def normal_parent_path(wp: str, flavour: str, low: int, high: int) -> str:
    name = f"Zll_basic_final_GN2v01_passPCBTWP{wp}_{flavour}"
    return f"pTSplits/{name}/jet1_SV_mass_pt{low}to{high}_{name}"


def inclusive_hier3_path(category: str, low: int, high: int) -> str:
    return f"pTSplits/ZllCalibrationJoint65/jet1_SV_mass_pt{low}to{high}_{category}"


def finite_vector(values, context: str) -> np.ndarray:
    result = np.asarray(values, dtype=float)
    if result.shape != (3,) or np.any(~np.isfinite(result)):
        raise RuntimeError(f"Invalid three-bin vector for {context}: {result}")
    return result


def read_hist(root_file, object_path: str, context: str) -> tuple[np.ndarray, np.ndarray]:
    hist = root_file.Get(object_path)
    if not hist:
        raise RuntimeError(f"Missing required ROOT histogram: {context}; {object_path}")
    if not hist.InheritsFrom("TH1") or int(hist.GetDimension()) != 1:
        raise TypeError(
            f"Wrong ROOT histogram type/dimension for {context}: {object_path}, "
            f"{hist.ClassName()} / {hist.GetDimension()}"
        )
    n_bins = int(hist.GetNbinsX())
    if n_bins not in (3, 25) or int(hist.GetSumw2N()) <= 0:
        raise RuntimeError(
            f"Wrong ROOT axis or missing Sumw2 for {context}: {object_path}, "
            f"bins={hist.GetNbinsX()}, Sumw2N={hist.GetSumw2N()}"
        )
    axis = hist.GetXaxis()
    if n_bins == 25:
        edges = (
            (axis.GetBinLowEdge(1), -1000.0),
            (axis.GetBinUpEdge(1), 0.0),
            (axis.GetBinLowEdge(2), 0.0),
            (axis.GetBinUpEdge(13), 3000.0),
            (axis.GetBinLowEdge(14), 3000.0),
            (axis.GetBinUpEdge(25), 6000.0),
        )
        ranges = MASS_BINS
    else:
        edges = tuple(
            (axis.GetBinLowEdge(i), expected)
            for i, expected in ((1, -1000.0), (2, 0.0), (3, 3000.0))
        ) + tuple(
            (axis.GetBinUpEdge(i), expected)
            for i, expected in ((1, 0.0), (2, 3000.0), (3, 6000.0))
        )
        ranges = ((1, 1), (2, 2), (3, 3))
    if any(not math.isclose(float(observed), expected, rel_tol=0.0, abs_tol=1e-10)
           for observed, expected in edges):
        raise RuntimeError(f"Unexpected fit-mSV bin edges for {context}: {edges}")
    values, variances = [], []
    for first, last in ranges:
        values.append(math.fsum(float(hist.GetBinContent(i)) for i in range(first, last + 1)))
        variances.append(math.fsum(float(hist.GetBinError(i)) ** 2 for i in range(first, last + 1)))
    values = finite_vector(values, context)
    variances = finite_vector(variances, context + " Sumw2")
    if np.any(variances < 0):
        raise RuntimeError(f"Negative Sumw2 in {context}: {variances}")
    return values, variances


def load_files() -> dict[str, object]:
    files = {}
    samples = (*PRIMARY.values(), *COMMON)
    for sample in samples:
        path = INPUTS / f"{sample}_run3.root"
        if not path.is_file():
            raise FileNotFoundError(f"Missing fit input for sample {sample}: {path}")
        root_file = ROOT.TFile.Open(str(path), "READ")
        if not root_file or root_file.IsZombie():
            raise OSError(f"Could not open fit input ROOT file: {path}")
        files[sample] = root_file
    return files


def verify_partitions(files: dict[str, object]) -> None:
    """Require each staged b/c/light child split to close to its exact parent."""
    for sample, root_file in files.items():
        for low, high in PT_BINS:
            for wp in ("100", "90", "85", "77", "70"):
                for flavour in FLAVOURS:
                    parent, parent_v = read_hist(
                        root_file, normal_parent_path(wp, flavour, low, high),
                        f"{sample}/{wp}/{flavour}/{low}-{high} inclusive CvsLight parent",
                    )
                    children, child_vars = [], []
                    for child in ("C_low_t0p90", "C_high_t0p90"):
                        region = Region("normal", "", wp, "", child, ("normal", wp))
                        y, v = read_hist(
                            root_file, hist_path(region, flavour, low, high),
                            f"{sample}/{wp}/{flavour}/{child}/{low}-{high}",
                        )
                        children.append(y)
                        child_vars.append(v)
                    for label, observed, expected in (
                        ("SumW", np.sum(children, axis=0), parent),
                        ("Sumw2", np.sum(child_vars, axis=0), parent_v),
                    ):
                        if not np.allclose(observed, expected, rtol=1e-8, atol=1e-9):
                            raise RuntimeError(
                                f"CvsLight {label} fails closure: {sample}/{wp}/{flavour}/"
                                f"{low}-{high}; children={observed}, parent={expected}"
                            )
            for flavour in FLAVOURS:
                parent, parent_v = read_hist(
                    root_file, normal_parent_path("65", flavour, low, high),
                    f"{sample}/65/{flavour}/{low}-{high} inclusive parent",
                )
                child_values, child_vars = [], []
                for category in HIER3:
                    region = Region("hier3", "65-0", "65", "65", category, ("hier3", "65"))
                    y, v = read_hist(
                        root_file, hist_path(region, flavour, low, high),
                        f"{sample}/HIER3/{flavour}/{category}/{low}-{high}",
                    )
                    child_values.append(y)
                    child_vars.append(v)
                for label, observed, expected in (
                    ("SumW", np.sum(child_values, axis=0), parent),
                    ("Sumw2", np.sum(child_vars, axis=0), parent_v),
                ):
                    if not np.allclose(observed, expected, rtol=1e-8, atol=1e-9):
                        raise RuntimeError(
                            f"HIER3 {label} fails closure: {sample}/{flavour}/{low}-{high}; "
                            f"children={observed}, parent={expected}"
                        )


def load_templates(files: dict[str, object]):
    templates = {}
    for sample, root_file in files.items():
        for region in REGIONS:
            for flavour in FLAVOURS:
                for low, high in PT_BINS:
                    key = (region.key, flavour, low, high)
                    templates[(sample, *key)] = read_hist(
                        root_file, hist_path(region, flavour, low, high),
                        f"{sample}/{region.key}/{flavour}/{low}-{high}",
                    )
    return templates


def load_direct_truth() -> dict[tuple[str, int, int, str, str], float]:
    rows = list(csv.DictReader(TRUTH_CSV.open(newline="", encoding="utf-8")))
    result = {}
    for row in rows:
        generator = {
            "MadGraph+Pythia8": "MadGraph",
            "Powheg+Pythia8": "Powheg",
        }.get(row["generator_alternative"])
        if generator is None:
            continue
        wp = row["working_point"]
        if wp.startswith("65 union"):
            wp = "65"
        key = (
            generator, int(row["pt_low_GeV"]), int(row["pt_high_GeV"]),
            row["flavour"], wp,
        )
        value = float(row["independent_direct_truth_sf"])
        if not math.isfinite(value) or value <= 0:
            raise RuntimeError(f"Invalid direct-truth SF in {TRUTH_CSV}: {key}={value}")
        if key in result and not math.isclose(result[key], value, rel_tol=1e-12, abs_tol=1e-12):
            raise RuntimeError(f"Conflicting direct-truth SF values for {key}")
        result[key] = value
    expected = {
        (g, low, high, flavour, wp)
        for g in GENERATORS for low, high in PT_BINS for flavour in FLAVOURS
        for wp in ("90", "85", "77", "70", "65")
    }
    if set(result) != expected:
        raise RuntimeError(
            f"Direct-truth SF table is incomplete: missing={expected-set(result)}, "
            f"extra={set(result)-expected}"
        )
    return result


def config_path(generator: str) -> Path:
    fit_id = f"zll_causal_sherpa_{generator.lower()}_cvslall_hier3_sf65_start_1p0"
    return CAMPAIGN / "runs" / fit_id / "trex/configs" / f"config_SIM_CAL_GN2v01_PCBT_HyPER_{fit_id}.config"


def parse_all_anti_expressions(config: Path) -> dict[tuple[int, int, str], ast.AST]:
    result = {}
    current = None
    for line in config.read_text(encoding="utf-8").splitlines():
        if line.startswith("NormFactor: "):
            current = line.split(":", 1)[1].strip()
            continue
        if current and line.strip().startswith("Expression:"):
            match = re.fullmatch(r"AntiSF([bcl])_(\d+)_(\d+)", current)
            if not match:
                continue
            flavour, low, high = match.groups()
            expression = line.split(":", 1)[1].split(":", 1)[0].strip()
            result[(int(low), int(high), flavour)] = ast.parse(expression, mode="eval").body
    expected = {
        (low, high, flavour)
        for low, high in PT_BINS for flavour in FLAVOURS
    }
    if set(result) != expected:
        raise RuntimeError(
            f"AntiSF expressions are incomplete in {config}: missing={expected-set(result)}"
        )
    return result


def scale_oracle(source, group, factors: dict[tuple, np.ndarray | float]) -> None:
    for key in group:
        factor = factors[key]
        if np.isscalar(factor):
            factor = np.full(3, float(factor))
        factor = finite_vector(factor, f"oracle scale {key}")
        y, v = source[key]
        source[key] = (y * factor, v * factor * factor)


def make_oracle(
    generator: str,
    source,
    sherpa,
    pT: tuple[int, int],
    oracle: str,
) -> tuple[dict, dict[str, float]]:
    support = {
        "unsupported_shape_bins": 0,
        "unsupported_shape_groups": 0,
        "signed_shape_groups": 0,
        "uncovered_nominal_shape_sumw": 0.0,
        "nominal_shape_sumw": 0.0,
    }
    result = {
        key: (values.copy(), variances.copy())
        for key, (values, variances) in source.items()
        if key[2:4] == pT
    }
    if oracle == "baseline":
        return result, support
    if oracle == "Z0_parent_flavour":
        alt_totals = {f: 0.0 for f in FLAVOURS}
        nom_totals = {f: 0.0 for f in FLAVOURS}
        for region in REGIONS:
            for flavour in FLAVOURS:
                key = (region.key, flavour, *pT)
                alt_totals[flavour] += math.fsum(result[key][0])
                nom_totals[flavour] += math.fsum(sherpa[key][0])
        alt_total = math.fsum(alt_totals.values())
        nom_total = math.fsum(nom_totals.values())
        if min(alt_total, nom_total) <= 0:
            raise RuntimeError(f"Invalid Z0 parent total for {generator}/{pT}: {alt_totals}, {nom_totals}")
        factors = {}
        for region in REGIONS:
            for flavour in FLAVOURS:
                if alt_totals[flavour] <= 0 or nom_totals[flavour] <= 0:
                    raise RuntimeError(
                        f"Invalid Z0 parent flavour total for {generator}/{pT}/{flavour}: "
                        f"alt={alt_totals[flavour]}, Sherpa={nom_totals[flavour]}"
                    )
                # Match the alternative's total selected parent yield while
                # replacing only its b/c/light fractions by the Sherpa fractions.
                factor = (nom_totals[flavour] / nom_total) / (alt_totals[flavour] / alt_total)
                factors[(region.key, flavour, *pT)] = factor
        scale_oracle(result, list(factors), factors)
        return result, support
    if oracle not in ("Z1_child_migration", "Z1_plus_Z2"):
        if oracle != "Z2_conditional_msv":
            raise ValueError(f"Unknown oracle: {oracle}")

    if oracle in ("Z1_child_migration", "Z1_plus_Z2"):
        groups: dict[tuple, list[Region]] = {}
        for region in REGIONS:
            if region.kind == "normal":
                groups.setdefault(region.parent_key, []).append(region)
        # In HIER3, RAW_HIGH and RAW_LOW are distinct raw-GN2 tag states.
        # Z1 is specifically the CvsLight child split inside RAW_LOW; keep the
        # RAW_HIGH/RAW_LOW population fixed so this oracle does not absorb a
        # tag-state migration effect.
        hier3_raw_low_children = [
            region for region in REGIONS
            if region.kind == "hier3" and region.child in ("RAW_LOW_C_HIGH", "RAW_LOW_C_LOW")
        ]
        if len(hier3_raw_low_children) != 2:
            raise RuntimeError(
                f"HIER3 CvsLight child definition is incomplete: {hier3_raw_low_children}"
            )
        groups[("hier3_raw_low_cvs", "65")] = hier3_raw_low_children
        factors = {}
        for parent_key, children in groups.items():
            for flavour in FLAVOURS:
                alt_child = {
                    region.key: math.fsum(result[(region.key, flavour, *pT)][0])
                    for region in children
                }
                nom_child = {
                    region.key: math.fsum(sherpa[(region.key, flavour, *pT)][0])
                    for region in children
                }
                alt_total = math.fsum(alt_child.values())
                nom_total = math.fsum(nom_child.values())
                if not math.isfinite(alt_total + nom_total) or alt_total <= 0 or nom_total <= 0:
                    raise RuntimeError(
                        f"Invalid Z1 parent support for {generator}/{pT}/{flavour}/{parent_key}: "
                        f"alt={alt_child}, Sherpa={nom_child}"
                    )
                for region in children:
                    a, n = alt_child[region.key], nom_child[region.key]
                    if a <= 0 or n < 0:
                        raise RuntimeError(
                            f"Invalid Z1 child fraction for {generator}/{pT}/{flavour}/"
                            f"{region.key}: alt={a}, Sherpa={n}"
                        )
                    factor = (n / nom_total) / (a / alt_total)
                    factors[(region.key, flavour, *pT)] = factor
        scale_oracle(result, list(factors), factors)

    if oracle in ("Z2_conditional_msv", "Z1_plus_Z2"):
        factors = {}
        for region in REGIONS:
            for flavour in FLAVOURS:
                key = (region.key, flavour, *pT)
                alt_values = result[key][0]
                nom_values = sherpa[key][0]
                alt_total = math.fsum(alt_values)
                nom_total = math.fsum(nom_values)
                if not math.isfinite(alt_total + nom_total) or nom_total <= 0:
                    support["signed_shape_groups"] += 1
                    continue
                support["nominal_shape_sumw"] += nom_total
                if np.any(alt_values < 0) or np.any(nom_values < 0):
                    support["signed_shape_groups"] += 1
                    continue
                unsupported = (alt_values <= MIN_RATIO_SUPPORT) & (nom_values > MIN_RATIO_SUPPORT)
                unsupported_indices = np.flatnonzero(unsupported)
                if len(unsupported_indices):
                    support["unsupported_shape_groups"] += 1
                    support["unsupported_shape_bins"] += int(len(unsupported_indices))
                    support["uncovered_nominal_shape_sumw"] += math.fsum(
                        float(nom_values[i]) for i in unsupported_indices
                    )
                supported = ~unsupported
                supported_nominal = math.fsum(float(nom_values[i]) for i in np.flatnonzero(supported))
                if supported_nominal <= 0:
                    support["signed_shape_groups"] += 1
                    continue
                supported_alt_total = alt_total - math.fsum(
                    float(alt_values[i]) for i in unsupported_indices
                )
                group_factors = {}
                for index in np.flatnonzero(supported):
                    a, n = float(alt_values[index]), float(nom_values[index])
                    if a <= MIN_RATIO_SUPPORT:
                        if n > MIN_RATIO_SUPPORT:
                            raise RuntimeError(
                                f"Z2 common-support bookkeeping failed for {generator}/{pT}/"
                                f"{flavour}/{region.key}/{MASS_LABELS[index]}: alt={a}, Sherpa={n}"
                            )
                        factor = 1.0
                    elif n <= MIN_RATIO_SUPPORT:
                        factor = 0.0
                    else:
                        target = supported_alt_total * n / supported_nominal
                        factor = target / a
                    group_factors[int(index)] = float(factor)
                factors.update({
                    (region.key, flavour, *pT, index): factor
                    for index, factor in group_factors.items()
                })
        for key, factor in factors.items():
            region_key, flavour, low, high, index = key
            y, v = result[(region_key, flavour, low, high)]
            y_new, v_new = y.copy(), v.copy()
            y_new[index] *= factor
            v_new[index] *= factor * factor
            result[(region_key, flavour, low, high)] = (y_new, v_new)
    return result, support


def bounded_norm_profile(observations, variances, signals, context: str) -> dict[str, float]:
    design = np.asarray([signals[f] for f in FLAVOURS], dtype=float).T
    y = np.asarray(observations, dtype=float)
    var = np.asarray(variances, dtype=float)
    if design.shape != (len(y), 3) or len(y) != len(var):
        raise RuntimeError(f"Incompatible normalization profile vectors: {context}")
    if np.any(~np.isfinite(design)) or np.any(~np.isfinite(y)) or np.any(~np.isfinite(var)) or np.any(var <= 0):
        raise RuntimeError(f"Invalid normalization profile inputs: {context}")
    weights = 1.0 / var
    matrix = design.T @ (weights[:, None] * design)
    rhs = design.T @ (weights * y)
    best = None
    for state in __import__("itertools").product(("free", "low", "high"), repeat=3):
        candidate = np.zeros(3, dtype=float)
        fixed = {}
        for i, value in enumerate(state):
            if value == "low":
                fixed[i] = 0.3
                candidate[i] = 0.3
            elif value == "high":
                fixed[i] = 2.0
                candidate[i] = 2.0
        free = [i for i in range(3) if i not in fixed]
        if free:
            rhs_free = rhs[free].copy()
            if fixed:
                fixed_ids = list(fixed)
                rhs_free -= matrix[np.ix_(free, fixed_ids)] @ candidate[fixed_ids]
            try:
                candidate[free] = np.linalg.solve(matrix[np.ix_(free, free)], rhs_free)
            except np.linalg.LinAlgError:
                candidate[free] = np.linalg.lstsq(matrix[np.ix_(free, free)], rhs_free, rcond=None)[0]
            if np.any(candidate[free] < 0.3 - 1e-10) or np.any(candidate[free] > 2.0 + 1e-10):
                continue
        residual = y - design @ candidate
        objective = float(np.sum(weights * residual * residual))
        if best is None or objective < best[0]:
            best = (objective, candidate.copy())
    if best is None:
        raise RuntimeError(f"No bounded Norm_Zll profile solution: {context}")
    return dict(zip(FLAVOURS, map(float, best[1]), strict=True))


def component_rows_for_oracle(generator: str, oracle: str, oracle_data, templates, truth, anti_expr):
    rows = []
    norms = {}
    for low, high in PT_BINS:
        observations, variances = [], []
        signals = {f: [] for f in FLAVOURS}
        components = []
        for region in REGIONS:
            for mass_index, mass_label in enumerate(MASS_LABELS):
                observed = 0.0
                variance = 0.0
                signal_by_flavour = {}
                for flavour in FLAVOURS:
                    key = (region.key, flavour, low, high)
                    alt_primary, alt_primary_v = oracle_data[key]
                    common_y, common_v = np.zeros(3), np.zeros(3)
                    for sample in COMMON:
                        y, v = templates[(sample, *key)]
                        common_y += y
                        common_v += v
                    nom_primary, nom_primary_v = templates[(PRIMARY["Sherpa"], *key)]
                    nominal_y = float(nom_primary[mass_index] + common_y[mass_index])
                    nominal_v = float(nom_primary_v[mass_index] + common_v[mass_index])
                    alt_y = float(alt_primary[mass_index] + common_y[mass_index])
                    alt_v = float(alt_primary_v[mass_index] + common_v[mass_index])
                    sf = truth[(generator, low, high, flavour, region.parameter)] if region.parameter != "Anti" else None
                    if region.parameter == "Anti":
                        values = {
                            f"SF{flavour}_pcbt{wp}_{low}_{high}":
                                truth[(generator, low, high, flavour, wp)]
                            for wp in ("90", "85", "77", "70", "65")
                        }
                        expression_value, _ = influence.dual(anti_expr[(low, high, flavour)], values)
                        sf = float(expression_value)
                    if not math.isfinite(sf) or sf <= 0:
                        raise RuntimeError(f"Invalid direct-truth SF {generator}/{flavour}/{low}-{high}/{region.parameter}: {sf}")
                    observed += alt_y
                    variance += alt_v + sf * sf * nominal_v
                    signals[flavour].append(sf * nominal_y)
                    signal_by_flavour[flavour] = {
                        "alt_y": alt_y,
                        "alt_v": alt_v,
                        "nominal_y": nominal_y,
                        "nominal_v": nominal_v,
                        "sf": sf,
                    }
                observations.append(observed)
                variances.append(variance)
                components.append((region, mass_label, mass_index, signal_by_flavour))
        norms[(low, high)] = bounded_norm_profile(
            observations, variances, signals, f"{generator}/{oracle}/{low}-{high}"
        )
        for region, mass_label, mass_index, by_flavour in components:
            for flavour in FLAVOURS:
                item = by_flavour[flavour]
                norm = norms[(low, high)][flavour]
                model_y = norm * item["sf"] * item["nominal_y"]
                model_v = norm * norm * item["sf"] * item["sf"] * item["nominal_v"]
                rows.append({
                    "generator": generator,
                    "region_kind": region.kind,
                    "pcbt_interval": region.interval,
                    "pcbt_parameter": region.parameter,
                    "pt_low_GeV": str(low),
                    "pt_high_GeV": str(high),
                    "child": region.child,
                    "truth_flavour": flavour,
                    "alternative_sumw": f"{item['alt_y']:.17g}",
                    "alternative_sumw2": f"{item['alt_v']:.17g}",
                    "applied_direct_truth_sf": f"{item['sf']:.17g}",
                    "profiled_Norm_Zll": f"{norm:.17g}",
                    "model_sumw_at_truth": f"{model_y:.17g}",
                    "model_sumw2_at_truth": f"{model_v:.17g}",
                    "residual_alt_minus_truth_model": f"{item['alt_y'] - model_y:.17g}",
                    "mass_bin": mass_label,
                })
    return rows, norms


def fit_leverage_summary(rows, generator: str, config: Path):
    anti_expr = influence.parse_anti_sfl(config)
    cells, norm_names, sf_names = influence.make_cells(rows, anti_expr)
    local = [cell for cell in cells if cell["generator"] == generator]
    y = np.asarray([cell["residual"] for cell in local], dtype=float)
    variance = np.asarray([cell["variance"] for cell in local], dtype=float)
    root_weight = 1.0 / np.sqrt(variance)
    all_names = norm_names + sf_names
    design = np.asarray([[cell["derivative"][name] for name in all_names] for cell in local], dtype=float)
    if design.shape != (len(local), len(all_names)) or np.any(~np.isfinite(design)):
        raise RuntimeError(f"Invalid likelihood derivative matrix for {generator}: {design.shape}")
    norm_count = len(norm_names)
    d_norm = design[:, :norm_count]
    d_sf = design[:, norm_count:]
    residual_after_norm = influence.weighted_projection(d_norm, y, root_weight)
    sf_after_norm = np.column_stack([
        influence.weighted_projection(d_norm, d_sf[:, i], root_weight)
        for i in range(d_sf.shape[1])
    ])
    coefficients = np.linalg.lstsq(
        sf_after_norm * root_weight[:, None], residual_after_norm * root_weight,
        rcond=None,
    )[0]
    final_residual = residual_after_norm - sf_after_norm @ coefficients
    chi2_norm = float(np.dot(residual_after_norm * root_weight, residual_after_norm * root_weight))
    chi2_after_sf = float(np.dot(final_residual * root_weight, final_residual * root_weight))
    sf_leverage_chi2 = max(0.0, chi2_norm - chi2_after_sf)

    shifts = {}
    for index, name in enumerate(sf_names):
        other = np.delete(design, norm_count + index, axis=1)
        d_profiled = influence.weighted_projection(other, design[:, norm_count + index], root_weight)
        r_profiled = influence.weighted_projection(other, y, root_weight)
        information = float(np.dot(d_profiled * root_weight, d_profiled * root_weight))
        if not math.isfinite(information) or information <= 0:
            raise RuntimeError(f"No conditional information for {generator}/{name}/{rows[0]['pt_low_GeV']}")
        score = float(np.dot(d_profiled * root_weight, r_profiled * root_weight))
        shifts[name] = {
            "delta": score / information,
            "sigma": 1.0 / math.sqrt(information),
        }
    return {
        "cell_count": len(local),
        "raw_chi2_after_norm": chi2_norm,
        "chi2_after_all_sfl_directions": chi2_after_sf,
        "sf_leverage_chi2": sf_leverage_chi2,
        "shifts": shifts,
    }


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write an empty oracle product: {path}")
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite existing oracle product: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    for output in (
        RESULTS / "ZLL_CAUSAL_ORACLE_DECOMPOSITION.csv",
        RESULTS / "ZLL_CAUSAL_ORACLE_SF_BIAS.csv",
    ):
        if output.exists():
            raise FileExistsError(f"Existing oracle output will not be overwritten: {output}")
    files = load_files()
    try:
        verify_partitions(files)
        templates = load_templates(files)
        truth = load_direct_truth()
        oracle_rows = []
        sf_bias_rows = []
        for generator in GENERATORS:
            source_name = PRIMARY[generator]
            source = {
                (region.key, flavour, low, high): tuple(
                    array.copy() for array in templates[(source_name, region.key, flavour, low, high)]
                )
                for region in REGIONS for flavour in FLAVOURS for low, high in PT_BINS
            }
            sherpa = {
                (region.key, flavour, low, high): templates[(PRIMARY["Sherpa"], region.key, flavour, low, high)]
                for region in REGIONS for flavour in FLAVOURS for low, high in PT_BINS
            }
            for oracle in ORACLES:
                oracle_support = {
                    "unsupported_shape_bins": 0,
                    "unsupported_shape_groups": 0,
                    "signed_shape_groups": 0,
                    "uncovered_nominal_shape_sumw": 0.0,
                    "nominal_shape_sumw": 0.0,
                }
                if oracle == "baseline":
                    oracle_data = source
                else:
                    oracle_data = {}
                    for low, high in PT_BINS:
                        oracle_pt, support_pt = make_oracle(
                            generator, source, sherpa, (low, high), oracle
                        )
                        oracle_data.update(oracle_pt)
                        for name, value in support_pt.items():
                            oracle_support[name] += value
                config = config_path(generator)
                if not config.is_file():
                    raise FileNotFoundError(f"Missing exact start=1.0 generated config: {config}")
                component_rows, norms = component_rows_for_oracle(
                    generator, oracle, oracle_data, templates, truth,
                    parse_all_anti_expressions(config),
                )
                leverage = fit_leverage_summary(component_rows, generator, config)
                oracle_rows.append({
                    "generator": generator,
                    "oracle": oracle,
                    "fit_cell_count": leverage["cell_count"],
                    "source_chi2_after_profiled_Norm_Zll": f"{leverage['raw_chi2_after_norm']:.12g}",
                    "source_chi2_reduction_vs_baseline_fraction": "",
                    "chi2_after_all_SFl_directions": f"{leverage['chi2_after_all_sfl_directions']:.12g}",
                    "SFl_leverage_chi2": f"{leverage['sf_leverage_chi2']:.12g}",
                    "SFl_leverage_chi2_reduction_vs_baseline_fraction": "",
                    "SFl_bias_pull_rms": "",
                    "SFl_bias_pull_max_abs": "",
                    "delta_SFl90_60_140": f"{leverage['shifts']['SFl_pcbt90_60_140']['delta']:.12g}",
                    "delta_SFl85_60_140": f"{leverage['shifts']['SFl_pcbt85_60_140']['delta']:.12g}",
                    "shape_support_status": (
                        "not_applicable" if oracle not in ("Z2_conditional_msv", "Z1_plus_Z2")
                        else "full" if oracle_support["unsupported_shape_bins"] == 0
                        and oracle_support["signed_shape_groups"] == 0 else "partial_common_support"
                    ),
                    "unsupported_shape_bins": str(int(oracle_support["unsupported_shape_bins"])),
                    "unsupported_shape_groups": str(int(oracle_support["unsupported_shape_groups"])),
                    "signed_shape_groups": str(int(oracle_support["signed_shape_groups"])),
                    "uncovered_nominal_shape_fraction": (
                        f"{oracle_support['uncovered_nominal_shape_sumw']/oracle_support['nominal_shape_sumw']:.12g}"
                        if oracle_support["nominal_shape_sumw"] > 0 else ""
                    ),
                    "normalization_profile": repr(norms),
                    "scope": "primary Z+jets oracle; common backgrounds fixed; direct truth SFs; diagonal Sumw2; Norm_Zll profiled; linearized existing-SFl leverage",
                })
                for name, values in leverage["shifts"].items():
                    sf_bias_rows.append({
                        "generator": generator,
                        "oracle": oracle,
                        "sfl_coordinate": name,
                        "predicted_delta_sfl": f"{values['delta']:.12g}",
                        "conditional_sigma": f"{values['sigma']:.12g}",
                        "predicted_bias_pull": f"{values['delta'] / values['sigma']:.12g}",
                    })
        # Add reductions and bias pull summaries only after all baselines exist.
        baseline = {
            row["generator"]: row for row in oracle_rows if row["oracle"] == "baseline"
        }
        bias_by_key = {
            (row["generator"], row["oracle"]): [] for row in oracle_rows
        }
        for row in sf_bias_rows:
            bias_by_key[(row["generator"], row["oracle"])].append(abs(float(row["predicted_bias_pull"])))
        for row in oracle_rows:
            gen = row["generator"]
            base_row = baseline[gen]
            raw, raw_base = float(row["source_chi2_after_profiled_Norm_Zll"]), float(base_row["source_chi2_after_profiled_Norm_Zll"])
            sf_chi2, sf_base = float(row["SFl_leverage_chi2"]), float(base_row["SFl_leverage_chi2"])
            row["source_chi2_reduction_vs_baseline_fraction"] = f"{(raw_base-raw)/raw_base:.12g}" if raw_base else ""
            row["SFl_leverage_chi2_reduction_vs_baseline_fraction"] = f"{(sf_base-sf_chi2)/sf_base:.12g}" if sf_base else ""
            pulls = bias_by_key[(gen, row["oracle"])]
            row["SFl_bias_pull_rms"] = f"{math.sqrt(math.fsum(p*p for p in pulls)/len(pulls)):.12g}"
            row["SFl_bias_pull_max_abs"] = f"{max(pulls):.12g}"
        write_csv(RESULTS / "ZLL_CAUSAL_ORACLE_DECOMPOSITION.csv", oracle_rows)
        write_csv(RESULTS / "ZLL_CAUSAL_ORACLE_SF_BIAS.csv", sf_bias_rows)
        print(f"Wrote {len(oracle_rows)} oracle summaries and {len(sf_bias_rows)} SFl-bias rows")
        for row in oracle_rows:
            print(
                row["generator"], row["oracle"],
                "chi2", row["source_chi2_after_profiled_Norm_Zll"],
                "raw_reduction", row["source_chi2_reduction_vs_baseline_fraction"],
                "SF-leverage", row["SFl_leverage_chi2"],
                "leverage_reduction", row["SFl_leverage_chi2_reduction_vs_baseline_fraction"],
                "bias_pull_rms", row["SFl_bias_pull_rms"],
                "dSFl90/85", row["delta_SFl90_60_140"], row["delta_SFl85_60_140"],
            )
    finally:
        for root_file in files.values():
            root_file.Close()


if __name__ == "__main__":
    main()
