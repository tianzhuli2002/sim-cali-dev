#!/usr/bin/env python3
"""Measure Zll CvsLight × SV-mass response geometry in fit-facing inputs.

The source response is normalized inside each truth-flavour × probe-pT ×
exclusive-PCBT parent.  Its six cells are CvsLight-low/high crossed with the
three fit-native SV-mass states (no usable SV, 0–3 GeV, 3–6 GeV).  Weighted
Sumw2 is propagated through parent normalization.  This is a source-level
diagnostic, not an exact fit or a nuisance recommendation.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np


CAMPAIGN = Path(__file__).resolve().parents[1]
REPO = CAMPAIGN.parents[1]
TOOLS = CAMPAIGN / "tools"
RESULTS = CAMPAIGN / "continuation/zll/results"
PLOTS = CAMPAIGN / "continuation/zll/plots"
sys.path.insert(0, str(TOOLS))

import analyze_zll_causal_oracles as oracle  # noqa: E402
import analyze_zll_sf_influence as influence  # noqa: E402


SOURCES = {
    "Sherpa": oracle.PRIMARY["Sherpa"],
    "MadGraph": oracle.PRIMARY["MadGraph"],
    "Powheg": oracle.PRIMARY["Powheg"],
}
CHILDREN = ("C_low_t0p90", "C_high_t0p90")
MASS_LABELS = oracle.MASS_LABELS
SF_NAMES = influence.coordinate_names()
ORACLE_LABELS = {
    "baseline": "Baseline",
    "Z0_parent_flavour": "Z0 parent b/c/light fractions",
    "Z1_child_migration": "C CvsLight child migration",
    "V_sv_existence": "V usable-SV fraction",
    "S_conditional_mass": "S mSV shape given usable SV",
    "Z2_conditional_msv": "V+S joint SV-mass response",
    "Z1_plus_Z2": "C+V+S joint response",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write an empty table: {path}")
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite existing output: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def normalized_covariance(yields: np.ndarray, sumw2: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    total = math.fsum(map(float, yields))
    if not math.isfinite(total) or total <= 0:
        raise RuntimeError(f"Non-positive conditional-response parent SumW: {total}")
    if np.any(~np.isfinite(yields)) or np.any(~np.isfinite(sumw2)) or np.any(sumw2 < 0):
        raise RuntimeError("Non-finite yield or invalid Sumw2 in joint response")
    probability = yields / total
    jacobian = (np.eye(len(yields)) - probability[:, None] * np.ones((1, len(yields)))) / total
    covariance = jacobian @ np.diag(sumw2) @ jacobian.T
    covariance = 0.5 * (covariance + covariance.T)
    return probability, covariance


def whiten_block(covariance: np.ndarray, vector: np.ndarray, tolerance: float = 1e-10):
    eigenvalues, eigenvectors = np.linalg.eigh(covariance)
    largest = max(float(np.max(eigenvalues)), 0.0)
    if largest <= 0:
        return np.empty(0), 0, 0.0
    if float(np.min(eigenvalues)) < -largest * 1e-8:
        raise RuntimeError(f"Pooled normalized covariance is not PSD: {eigenvalues}")
    keep = eigenvalues > largest * tolerance
    if not np.any(keep):
        return np.empty(0), 0, largest
    coordinates = (eigenvectors[:, keep].T @ vector) / np.sqrt(eigenvalues[keep])
    return coordinates, int(np.count_nonzero(keep)), largest


def make_v_oracle(generator, source, sherpa, pT):
    """Match P(no usable SV | C child), preserving each child's total yield."""
    result = {
        key: (values.copy(), variances.copy())
        for key, (values, variances) in source.items() if key[2:4] == pT
    }
    support = {"groups": 0, "transformed": 0, "signed_or_invalid": 0,
               "unsupported": 0, "uncovered_nominal_sumw": 0.0,
               "nominal_sumw": 0.0}
    for region in oracle.REGIONS:
        for flavour in oracle.FLAVOURS:
            key = (region.key, flavour, *pT)
            y, v = result[key]
            n, _ = sherpa[key]
            support["groups"] += 1
            total_alt, total_nom = math.fsum(y), math.fsum(n)
            valid_alt, valid_nom = math.fsum(y[1:]), math.fsum(n[1:])
            if (np.any(y < 0) or np.any(n < 0) or total_alt <= 0 or total_nom <= 0
                    or valid_alt <= 0 or valid_nom <= 0):
                support["signed_or_invalid"] += 1
                support["uncovered_nominal_sumw"] += max(total_nom, 0.0)
                support["nominal_sumw"] += max(total_nom, 0.0)
                continue
            target = np.array([
                total_alt * n[0] / total_nom,
                total_alt * valid_nom / total_nom,
            ])
            current = np.array([y[0], valid_alt])
            if np.any((current == 0) & (target > 0)):
                support["unsupported"] += 1
                support["uncovered_nominal_sumw"] += max(total_nom, 0.0)
                support["nominal_sumw"] += max(total_nom, 0.0)
                continue
            factors = np.ones(3, dtype=float)
            factors[0] = target[0] / current[0] if current[0] != 0 else 1.0
            factors[1:] = target[1] / current[1] if current[1] != 0 else 1.0
            result[key] = (y * factors, v * factors * factors)
            support["transformed"] += 1
            support["nominal_sumw"] += max(total_nom, 0.0)
    return result, support


def make_s_oracle(generator, source, sherpa, pT):
    """Match mSV mass conditional on a usable SV, preserving V and child yield."""
    result = {
        key: (values.copy(), variances.copy())
        for key, (values, variances) in source.items() if key[2:4] == pT
    }
    support = {"groups": 0, "transformed": 0, "signed_or_invalid": 0,
               "unsupported": 0, "uncovered_nominal_sumw": 0.0,
               "nominal_sumw": 0.0}
    for region in oracle.REGIONS:
        for flavour in oracle.FLAVOURS:
            key = (region.key, flavour, *pT)
            y, v = result[key]
            n, _ = sherpa[key]
            support["groups"] += 1
            valid_alt, valid_nom = math.fsum(y[1:]), math.fsum(n[1:])
            if (np.any(y < 0) or np.any(n < 0) or valid_alt <= 0 or valid_nom <= 0):
                support["signed_or_invalid"] += 1
                support["uncovered_nominal_sumw"] += max(math.fsum(n), 0.0)
                support["nominal_sumw"] += max(math.fsum(n), 0.0)
                continue
            target = valid_alt * n[1:] / valid_nom
            if np.any((y[1:] == 0) & (target > 0)):
                support["unsupported"] += 1
                support["uncovered_nominal_sumw"] += max(math.fsum(n), 0.0)
                support["nominal_sumw"] += max(math.fsum(n), 0.0)
                continue
            factors = np.ones(3, dtype=float)
            for local, index in enumerate((1, 2)):
                factors[index] = target[local] / y[index] if y[index] != 0 else 1.0
            result[key] = (y * factors, v * factors * factors)
            support["transformed"] += 1
            support["nominal_sumw"] += max(math.fsum(n), 0.0)
    return result, support


def fit_source_metrics(generator, oracle_name, oracle_data, templates, truth, config):
    rows, _ = oracle.component_rows_for_oracle(
        generator, oracle_name, oracle_data, templates, truth,
        oracle.parse_all_anti_expressions(config),
    )
    return rows, oracle.fit_leverage_summary(rows, generator, config)


def response_groups(templates):
    """Build 60 normal-WP parent vectors and propagated normalized covariances."""
    groups = {}
    support_rows = []
    sample_by_generator = SOURCES
    for region in oracle.REGIONS:
        if region.kind != "normal" or region.child != CHILDREN[0]:
            continue
        for flavour in oracle.FLAVOURS:
            for low, high in oracle.PT_BINS:
                key = (flavour, low, high, region.interval, region.parameter)
                vectors, variances = {}, {}
                for generator, sample in sample_by_generator.items():
                    y = []
                    v = []
                    for child in CHILDREN:
                        match = next(r for r in oracle.REGIONS
                                     if r.kind == "normal" and r.interval == region.interval
                                     and r.child == child)
                        values, sumw2 = templates[(sample, match.key, flavour, low, high)]
                        y.extend(map(float, values))
                        v.extend(map(float, sumw2))
                        for mass_index, mass_label in enumerate(MASS_LABELS):
                            cell_y, cell_v = float(values[mass_index]), float(sumw2[mass_index])
                            support_rows.append({
                                "generator": generator,
                                "truth_flavour": flavour,
                                "pt_low_GeV": low,
                                "pt_high_GeV": high,
                                "exclusive_pc_bt_interval": region.interval,
                                "pcbt_parameter": region.parameter,
                                "cvsl_child": child,
                                "sv_mass_state": mass_label,
                                "sumw": f"{cell_y:.17g}",
                                "sumw2": f"{cell_v:.17g}",
                                "neff_sumw_squared_over_sumw2": f"{cell_y*cell_y/cell_v:.17g}" if cell_v > 0 else "",
                                "signed_or_empty": "signed" if cell_y < 0 else "empty" if cell_v == 0 else "supported",
                            })
                    y = np.asarray(y, dtype=float)
                    v = np.asarray(v, dtype=float)
                    p, cov = normalized_covariance(y, v)
                    vectors[generator] = (y, v, p, cov)
                groups[key] = vectors
    expected = len(oracle.FLAVOURS) * len(oracle.PT_BINS) * 5
    if len(groups) != expected:
        raise RuntimeError(f"Expected {expected} CvsLight × mSV parents, found {len(groups)}")
    return groups, support_rows


def conditional_components(p_ref: np.ndarray, p_alt: np.ndarray):
    """Sequential P(C) -> P(V|C) -> P(mSV|V,C) decomposition."""
    ref = p_ref.reshape(2, 3)
    alt = p_alt.reshape(2, 3)
    ref_c = np.sum(ref, axis=1)
    alt_c = np.sum(alt, axis=1)
    if np.any(ref_c <= 0) or np.any(alt_c <= 0):
        raise RuntimeError(f"Non-positive C-child marginal: ref={ref_c}, alt={alt_c}")
    ref_cond = ref / ref_c[:, None]
    alt_cond = alt / alt_c[:, None]
    c_only = alt_c[:, None] * ref_cond
    q_cv = np.empty_like(ref)
    for child in range(2):
        ref_valid = math.fsum(map(float, ref_cond[child, 1:]))
        alt_valid = math.fsum(map(float, alt_cond[child, 1:]))
        if ref_valid <= 0 or alt_valid <= 0:
            raise RuntimeError(f"Non-positive valid-SV conditional support in child {child}")
        q_cv[child, 0] = alt_c[child] * alt_cond[child, 0]
        q_cv[child, 1:] = alt_c[child] * alt_valid * ref_cond[child, 1:] / ref_valid
    return {
        "C": (c_only - ref).reshape(-1),
        "V": (q_cv - c_only).reshape(-1),
        "S": (alt - q_cv).reshape(-1),
        "full": (alt - ref).reshape(-1),
    }


def geometry_vectors(groups):
    keys = sorted(groups)
    residuals = {g: [] for g in ("MadGraph", "Powheg")}
    covariances = {g: [] for g in ("MadGraph", "Powheg")}
    component_vectors = {g: {mode: [] for mode in ("C", "V", "S", "full")}
                         for g in ("MadGraph", "Powheg")}
    rows = []
    group_components = {}
    for key in keys:
        flavour, low, high, interval, parameter = key
        ref_y, ref_v, p_ref, c_ref = groups[key]["Sherpa"]
        for generator in ("MadGraph", "Powheg"):
            alt_y, alt_v, p_alt, c_alt = groups[key][generator]
            components = conditional_components(p_ref, p_alt)
            group_components[(generator, key)] = components
            cov = c_ref + c_alt
            residual = p_alt - p_ref
            residuals[generator].append(residual)
            covariances[generator].append(cov)
            for mode, vector in components.items():
                component_vectors[generator][mode].append(vector)
            for index, (child, mass) in enumerate((c, m) for c in CHILDREN for m in MASS_LABELS):
                rows.append({
                    "generator": generator,
                    "truth_flavour": flavour,
                    "pt_low_GeV": low,
                    "pt_high_GeV": high,
                    "exclusive_pc_bt_interval": interval,
                    "pcbt_parameter": parameter,
                    "cvsl_child": child,
                    "sv_mass_state": mass,
                    "sherpa_parent_probability": f"{p_ref[index]:.17g}",
                    "alternative_parent_probability": f"{p_alt[index]:.17g}",
                    "residual_alt_minus_sherpa": f"{residual[index]:.17g}",
                    "C_component": f"{components['C'][index]:.17g}",
                    "V_component_given_C": f"{components['V'][index]:.17g}",
                    "S_component_given_CV": f"{components['S'][index]:.17g}",
                    "joint_sumw2_effective_support_alt": f"{alt_y[index]**2/alt_v[index]:.17g}" if alt_v[index] > 0 else "",
                    "joint_sumw2_effective_support_sherpa": f"{ref_y[index]**2/ref_v[index]:.17g}" if ref_v[index] > 0 else "",
                    "alt_cell_has_negative_sumw": str(alt_y[index] < 0).lower(),
                    "sherpa_cell_has_negative_sumw": str(ref_y[index] < 0).lower(),
                })
    # The pooled metric gives both generator residuals the same bin-space whitening.
    pooled = [0.5 * (covariances["MadGraph"][i] + covariances["Powheg"][i])
              for i in range(len(keys))]
    white = {g: [] for g in ("MadGraph", "Powheg")}
    white_modes = {g: {mode: [] for mode in ("C", "V", "S", "full")}
                   for g in ("MadGraph", "Powheg")}
    retained_rank = 0
    metric_rank_by_group = {}
    for i, key in enumerate(keys):
        for generator in ("MadGraph", "Powheg"):
            coords, rank, largest = whiten_block(pooled[i], residuals[generator][i])
            white[generator].append(coords)
            retained_rank = max(retained_rank, rank)
            metric_rank_by_group[key] = (rank, largest)
            for mode in ("C", "V", "S", "full"):
                component_coords, _, _ = whiten_block(pooled[i], component_vectors[generator][mode][i])
                white_modes[generator][mode].append(component_coords)
    white = {g: np.concatenate(v) for g, v in white.items()}
    white_modes = {g: {m: np.concatenate(v) for m, v in modes.items()}
                   for g, modes in white_modes.items()}
    matrix = np.vstack([white["MadGraph"], white["Powheg"]])
    singular = np.linalg.svd(matrix, full_matrices=False)[1]
    total = float(np.sum(singular * singular))
    one_fraction = float(singular[0] ** 2 / total) if total > 0 else math.nan
    norm_product = np.linalg.norm(white["MadGraph"]) * np.linalg.norm(white["Powheg"])
    cos = float(np.dot(white["MadGraph"], white["Powheg"]) / norm_product) if norm_product > 0 else math.nan
    summary_rows = [{
        "metric": "covariance_whitened_joint_CxSV_mass",
        "scope": "normal exclusive PCBT intervals; truth flavour × probe pT parents; common block-diagonal pooled covariance",
        "weighted_cosine_MG_vs_Powheg": f"{cos:.17g}",
        "MG_whitened_norm_squared": f"{np.dot(white['MadGraph'], white['MadGraph']):.17g}",
        "Powheg_whitened_norm_squared": f"{np.dot(white['Powheg'], white['Powheg']):.17g}",
        "mode1_fraction_of_two_generator_matrix": f"{one_fraction:.17g}",
        "mode2_cumulative_fraction": "1",
        "singular_value_1": f"{singular[0]:.17g}" if len(singular) else "",
        "singular_value_2": f"{singular[1]:.17g}" if len(singular) > 1 else "",
        "pooled_covariance_rank": sum(metric_rank_by_group[k][0] for k in keys),
        "parent_count": len(keys),
        "component_factorization": "P(C) -> P(no usable SV or usable SV | C) -> P(mSV mass | usable SV,C); sequential components sum exactly to full residual",
    }]
    # Component energy along the full response; these signed terms sum to one.
    for generator in ("MadGraph", "Powheg"):
        full = white_modes[generator]["full"]
        norm2 = float(np.dot(full, full))
        for mode in ("C", "V", "S"):
            vec = white_modes[generator][mode]
            projection_fraction = float(np.dot(vec, full) / norm2) if norm2 > 0 else math.nan
            summary_rows.append({
                "metric": f"covariance_component_{mode}_{generator}",
                "scope": "sequential contribution to covariance-weighted joint residual",
                "weighted_cosine_MG_vs_Powheg": "",
                "MG_whitened_norm_squared": "" if generator != "MadGraph" else f"{np.dot(vec, vec):.17g}",
                "Powheg_whitened_norm_squared": "" if generator != "Powheg" else f"{np.dot(vec, vec):.17g}",
                "mode1_fraction_of_two_generator_matrix": f"{projection_fraction:.17g}",
                "mode2_cumulative_fraction": "",
                "singular_value_1": "",
                "singular_value_2": "",
                "pooled_covariance_rank": sum(metric_rank_by_group[k][0] for k in keys),
                "parent_count": len(keys),
                "component_factorization": "projection fraction; components may interfere and need not each be positive",
            })
    return summary_rows, rows, group_components, white, white_modes, keys


def profile_delta_sf(cells, norm_names, sf_names, delta_by_cell):
    local = cells
    variance = np.asarray([cell["variance"] for cell in local], dtype=float)
    root_weight = 1.0 / np.sqrt(variance)
    names = norm_names + sf_names
    design = np.asarray([[cell["derivative"][name] for name in names] for cell in local], dtype=float)
    delta = np.asarray([delta_by_cell.get(cell_key(cell), 0.0) for cell in local], dtype=float)
    if np.any(~np.isfinite(delta)) or np.any(~np.isfinite(design)):
        raise RuntimeError("Invalid source response or fit derivative in SFl projection")
    norm_count = len(norm_names)
    result = {}
    for index, name in enumerate(sf_names):
        other = np.delete(design, norm_count + index, axis=1)
        d_profiled = influence.weighted_projection(other, design[:, norm_count + index], root_weight)
        r_profiled = influence.weighted_projection(other, delta, root_weight)
        information = float(np.dot(d_profiled * root_weight, d_profiled * root_weight))
        score = float(np.dot(d_profiled * root_weight, r_profiled * root_weight))
        if information <= 0 or not math.isfinite(information):
            raise RuntimeError(f"No conditional information for SFl response {name}")
        result[name] = {"delta": score / information, "sigma": 1.0 / math.sqrt(information),
                        "pull": score / math.sqrt(information)}
    return result


def cell_key(cell):
    return (cell["region_kind"], cell["pcbt_interval"], cell["pcbt_parameter"],
            int(cell["pt_low_GeV"]), int(cell["pt_high_GeV"]), cell["child"], cell["mass_bin"])


def source_response_to_fit_rows(generator, templates, group_components, component_name):
    """Yield-weight a conditional-response component into 120 normal fit cells."""
    result = defaultdict(float)
    for region in oracle.REGIONS:
        if region.kind != "normal":
            continue
        for flavour in oracle.FLAVOURS:
            for low, high in oracle.PT_BINS:
                group_key = (flavour, low, high, region.interval, region.parameter)
                components = group_components[(generator, group_key)]
                component = components[component_name].reshape(2, 3)
                source_name = SOURCES[generator]
                alt_total = 0.0
                for child in CHILDREN:
                    sibling = next(r for r in oracle.REGIONS if r.kind == "normal"
                                   and r.interval == region.interval and r.child == child)
                    values, _ = templates[(source_name, sibling.key, flavour, low, high)]
                    alt_total += math.fsum(map(float, values))
                child_index = CHILDREN.index(region.child)
                values, _ = templates[(source_name, region.key, flavour, low, high)]
                for mass_index, mass_label in enumerate(MASS_LABELS):
                    # Sum over truth flavours when constructing the reconstructed fit cell.
                    result[("normal", region.interval, region.parameter, low, high,
                            region.child, mass_label)] += alt_total * float(component[child_index, mass_index])
    return result


def mode_geometry(rows_by_generator, candidate, sigma_by_generator):
    vectors = {}
    for generator in ("MadGraph", "Powheg"):
        before = rows_by_generator[generator]["baseline"]
        after = rows_by_generator[generator][candidate]
        pull = []
        for name in SF_NAMES:
            sigma = sigma_by_generator[generator][name]
            shift = before["shifts"][name]["delta"] - after["shifts"][name]["delta"]
            pull.append(shift / sigma)
        vectors[generator] = np.asarray(pull, dtype=float)
    matrix = np.vstack([vectors["MadGraph"], vectors["Powheg"]])
    singular = np.linalg.svd(matrix, full_matrices=False)[1]
    total = float(np.sum(singular * singular))
    one = float(singular[0]**2 / total) if total > 0 else math.nan
    norm_product = np.linalg.norm(vectors["MadGraph"]) * np.linalg.norm(vectors["Powheg"])
    cosine = float(np.dot(vectors["MadGraph"], vectors["Powheg"]) / norm_product) if norm_product > 0 else math.nan
    return vectors, cosine, one, singular


def make_plots(groups, sf_rows, mode_vectors):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    PLOTS.mkdir(parents=True, exist_ok=True)
    if any((PLOTS / name).exists() for name in ("ZLL_JOINT_RESPONSE_WP90_85_60_140.png",
                                                "ZLL_SFL_JOINT_RESPONSE_PULLS.png")):
        raise FileExistsError(f"Refusing to overwrite Zll continuation plots in {PLOTS}")

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8), constrained_layout=True)
    target_interval = {"90-85": ("SF90", 0), "85-77": ("SF85", 1)}
    for ax, (interval, (label, _)) in zip(axes, target_interval.items(), strict=True):
        key = ("l", 60, 140, interval, "90" if interval == "90-85" else "85")
        values = {}
        for generator in ("Sherpa", "MadGraph", "Powheg"):
            _y, _v, probability, _cov = groups[key][generator]
            values[generator] = probability.reshape(2, 3)
        x = np.arange(3)
        width = 0.24
        labels = ("Sherpa", "MadGraph", "Powheg")
        offsets = (-width, 0.0, width)
        for generator, offset in zip(labels, offsets, strict=True):
            low = values[generator][0]
            high = values[generator][1]
            ax.bar(x + offset, low, width, label=f"{generator} C low" if interval == "90-85" else None,
                   color={"Sherpa":"#4c78a8","MadGraph":"#f58518","Powheg":"#e45756"}[generator],
                   alpha=0.92)
            ax.bar(x + offset, high, width, bottom=low, hatch="//", edgecolor="white",
                   color={"Sherpa":"#4c78a8","MadGraph":"#f58518","Powheg":"#e45756"}[generator],
                   alpha=0.50, label=f"{generator} C high" if interval == "90-85" else None)
        ax.set_xticks(x, ("no usable SV", "SV mass 0–3 GeV", "SV mass 3–6 GeV"))
        ax.set_ylabel("conditional parent fraction")
        ax.set_title(f"light jets, 60–140 GeV, exclusive {interval} ({label})")
        ax.tick_params(axis="x", rotation=18)
        ax.grid(axis="y", alpha=0.25)
    axes[0].legend(frameon=False, fontsize=8, ncol=2)
    fig.savefig(PLOTS / "ZLL_JOINT_RESPONSE_WP90_85_60_140.png", dpi=180)
    fig.savefig(PLOTS / "ZLL_JOINT_RESPONSE_WP90_85_60_140.pdf")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(12, 5.3), constrained_layout=True)
    x = np.arange(len(SF_NAMES))
    width = 0.38
    for generator, offset, color in (("MadGraph", -width/2, "#f58518"),
                                     ("Powheg", width/2, "#e45756")):
        ax.bar(x + offset, mode_vectors[generator], width, label=generator, color=color)
    ax.axhline(0.0, color="black", linewidth=0.7)
    ax.set_xticks(x, [name.replace("SFl_pcbt", "").replace("_", "–") for name in SF_NAMES], rotation=65, ha="right")
    ax.set_ylabel("linearized SF pull removed by full C×V×S standardization")
    ax.set_title("Zll joint response effect on SFl influence coordinates")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(frameon=False)
    fig.savefig(PLOTS / "ZLL_SFL_JOINT_RESPONSE_PULLS.png", dpi=180)
    fig.savefig(PLOTS / "ZLL_SFL_JOINT_RESPONSE_PULLS.pdf")
    plt.close(fig)


def main():
    if not RESULTS.exists():
        RESULTS.mkdir(parents=True)
    outputs = [
        RESULTS / "ZLL_JOINT_RESPONSE_GEOMETRY.csv",
        RESULTS / "ZLL_JOINT_RESPONSE_CELLS.csv",
        RESULTS / "ZLL_JOINT_RESPONSE_SUPPORT.csv",
        RESULTS / "ZLL_JOINT_RESPONSE_SF_COORDINATES.csv",
        RESULTS / "ZLL_JOINT_RESPONSE_CANDIDATE_TABLE.csv",
        RESULTS / "ZLL_JOINT_RESPONSE_PROVENANCE.json",
    ]
    if any(path.exists() for path in outputs):
        raise FileExistsError("Existing Zll joint-response output found; refusing overwrite")

    files = oracle.load_files()
    try:
        oracle.verify_partitions(files)
        templates = oracle.load_templates(files)
        truth = oracle.load_direct_truth()
        configs = {g: oracle.config_path(g) for g in oracle.GENERATORS}
        for path in configs.values():
            if not path.is_file():
                raise FileNotFoundError(f"Missing exact generated fit config: {path}")

        # Verify this exact staged set matches the prior nine-file inventory.
        lineage = CAMPAIGN / "results/ZLL_POWHEG_RELINEAGED_INPUTS.csv"
        if not lineage.is_file():
            raise FileNotFoundError(f"Missing staged ROOT lineage table: {lineage}")
        lineage_rows = list(csv.DictReader(lineage.open(newline="", encoding="utf-8")))
        expected_hashes = {row["sample_file"]: row["sha256"] for row in lineage_rows}
        if set(expected_hashes) != {f"{sample}_run3.root" for sample in (*SOURCES.values(), *oracle.COMMON)}:
            raise RuntimeError(f"Staged input lineage does not cover the exact nine fit inputs: {expected_hashes}")
        actual_hashes = {}
        for sample in (*SOURCES.values(), *oracle.COMMON):
            path = oracle.INPUTS / f"{sample}_run3.root"
            actual_hash = sha256(path)
            actual_hashes[path.name] = actual_hash
            if actual_hash != expected_hashes[path.name]:
                raise RuntimeError(f"Staged input changed since lineage audit: {path}")

        groups, support_rows = response_groups(templates)
        geometry_rows, joint_rows, components, white, white_components, group_keys = geometry_vectors(groups)

        candidate_names = ("baseline", "Z0_parent_flavour", "Z1_child_migration", "V_sv_existence",
                           "S_conditional_mass", "Z2_conditional_msv", "Z1_plus_Z2")
        result_arrays = {g: {} for g in oracle.GENERATORS}
        result_metrics = {g: {} for g in oracle.GENERATORS}
        result_support = {g: {} for g in oracle.GENERATORS}
        for generator in oracle.GENERATORS:
            sample = SOURCES[generator]
            source = {
                (region.key, flavour, low, high): tuple(
                    array.copy() for array in templates[(sample, region.key, flavour, low, high)]
                )
                for region in oracle.REGIONS for flavour in oracle.FLAVOURS
                for low, high in oracle.PT_BINS
            }
            sherpa = {
                (region.key, flavour, low, high): templates[(SOURCES["Sherpa"], region.key, flavour, low, high)]
                for region in oracle.REGIONS for flavour in oracle.FLAVOURS
                for low, high in oracle.PT_BINS
            }
            candidate_data = {"baseline": source}
            support_by_candidate = {"baseline": {"status": "not_applicable"}}
            for candidate in ("Z0_parent_flavour", "Z1_child_migration", "Z2_conditional_msv", "Z1_plus_Z2"):
                made = {}
                support = defaultdict(float)
                for low, high in oracle.PT_BINS:
                    pT = (low, high)
                    transformed, one_support = oracle.make_oracle(generator, source, sherpa, pT, candidate)
                    made.update(transformed)
                    for name, value in one_support.items():
                        support[name] += value
                candidate_data[candidate] = made
                support_by_candidate[candidate] = dict(support)
            for candidate, maker in (("V_sv_existence", make_v_oracle),
                                     ("S_conditional_mass", make_s_oracle)):
                made = {}
                support = defaultdict(float)
                for low, high in oracle.PT_BINS:
                    transformed, one_support = maker(generator, source, sherpa, (low, high))
                    made.update(transformed)
                    for name, value in one_support.items():
                        support[name] += value
                candidate_data[candidate] = made
                support_by_candidate[candidate] = dict(support)
            result_arrays[generator] = candidate_data
            result_support[generator] = support_by_candidate
            for candidate in candidate_names:
                rows, summary = fit_source_metrics(
                    generator, candidate, candidate_data[candidate], templates, truth, configs[generator]
                )
                result_metrics[generator][candidate] = summary

        # Covariance- and fit-influence-weighted generator geometry.
        baseline_pulls = {g: np.asarray([
            result_metrics[g]["baseline"]["shifts"][name]["delta"] /
            result_metrics[g]["baseline"]["shifts"][name]["sigma"] for name in SF_NAMES
        ]) for g in oracle.GENERATORS}
        full_mode_vectors, full_cos, full_one, full_singular = mode_geometry(
            result_metrics, "Z1_plus_Z2",
            {g: {name: result_metrics[g]["baseline"]["shifts"][name]["sigma"] for name in SF_NAMES}
             for g in oracle.GENERATORS},
        )
        base_matrix = np.vstack([baseline_pulls[g] for g in ("MadGraph", "Powheg")])
        base_singular = np.linalg.svd(base_matrix, full_matrices=False)[1]
        base_total = float(np.sum(base_singular**2))
        base_one = float(base_singular[0]**2 / base_total) if base_total > 0 else math.nan
        base_norm = np.linalg.norm(baseline_pulls["MadGraph"]) * np.linalg.norm(baseline_pulls["Powheg"])
        base_cos = float(np.dot(baseline_pulls["MadGraph"], baseline_pulls["Powheg"]) / base_norm) if base_norm > 0 else math.nan

        geometry_rows.extend([
            {
                "metric": "baseline_SFl_influence_pull_vector",
                "scope": "all 20 normal-WP SFl coordinates; diagonal-Sumw2 source-level linear screen",
                "weighted_cosine_MG_vs_Powheg": f"{base_cos:.17g}",
                "MG_whitened_norm_squared": f"{np.dot(baseline_pulls['MadGraph'], baseline_pulls['MadGraph']):.17g}",
                "Powheg_whitened_norm_squared": f"{np.dot(baseline_pulls['Powheg'], baseline_pulls['Powheg']):.17g}",
                "mode1_fraction_of_two_generator_matrix": f"{base_one:.17g}",
                "mode2_cumulative_fraction": "1",
                "singular_value_1": f"{base_singular[0]:.17g}" if len(base_singular) else "",
                "singular_value_2": f"{base_singular[1]:.17g}" if len(base_singular)>1 else "",
                "pooled_covariance_rank": "",
                "parent_count": 20,
                "component_factorization": "SFl pull vectors are source-level fit-influence outputs; not the raw C×mSV covariance metric",
            },
            {
                "metric": "full_CxVxS_source_correction_SFl_influence",
                "scope": "change in linearized SFl pull caused by the total-preserving Z1+Z2 source oracle",
                "weighted_cosine_MG_vs_Powheg": f"{full_cos:.17g}",
                "MG_whitened_norm_squared": f"{np.dot(full_mode_vectors['MadGraph'], full_mode_vectors['MadGraph']):.17g}",
                "Powheg_whitened_norm_squared": f"{np.dot(full_mode_vectors['Powheg'], full_mode_vectors['Powheg']):.17g}",
                "mode1_fraction_of_two_generator_matrix": f"{full_one:.17g}",
                "mode2_cumulative_fraction": "1",
                "singular_value_1": f"{full_singular[0]:.17g}" if len(full_singular) else "",
                "singular_value_2": f"{full_singular[1]:.17g}" if len(full_singular)>1 else "",
                "pooled_covariance_rank": "",
                "parent_count": 20,
                "component_factorization": "Two-mode fraction is algebraically 100% for two generator vectors; one-mode alignment is the portability test",
            },
        ])

        sf_rows = []
        candidate_rows = []
        generator_oracle_rows = []
        for generator in oracle.GENERATORS:
            baseline = result_metrics[generator]["baseline"]
            baseline_sigma = {name: baseline["shifts"][name]["sigma"] for name in SF_NAMES}
            for candidate in candidate_names:
                summary = result_metrics[generator][candidate]
                source_reduction = ((baseline["raw_chi2_after_norm"] - summary["raw_chi2_after_norm"])
                                    / baseline["raw_chi2_after_norm"] if baseline["raw_chi2_after_norm"] else math.nan)
                leverage_reduction = ((baseline["sf_leverage_chi2"] - summary["sf_leverage_chi2"])
                                      / baseline["sf_leverage_chi2"] if baseline["sf_leverage_chi2"] else math.nan)
                pulls = {name: summary["shifts"][name]["delta"] / baseline_sigma[name] for name in SF_NAMES}
                top = sorted(SF_NAMES, key=lambda name: abs(pulls[name]), reverse=True)[:4]
                support = result_support[generator].get(candidate, {})
                status = "full" if not support.get("unsupported_shape_bins", 0) and not support.get("signed_shape_groups", 0) and not support.get("unsupported", 0) and not support.get("signed_or_invalid", 0) else "partial_or_signed"
                generator_oracle_rows.append({
                    "generator": generator,
                    "candidate": candidate,
                    "source_chi2_reduction_vs_baseline": f"{source_reduction:.17g}",
                    "SFl_leverage_chi2_reduction_vs_baseline": f"{leverage_reduction:.17g}",
                    "SFl_bias_pull_rms": f"{math.sqrt(math.fsum(p*p for p in pulls.values())/len(pulls)):.17g}",
                    "SFl_bias_pull_max_abs": f"{max(abs(p) for p in pulls.values()):.17g}",
                    "top_affected_coordinates": ";".join(f"{name}:{pulls[name]:+.4g}" for name in top),
                    "fit_status": "source_oracle_only_no_exact_fit",
                    "cov_qual": "not_applicable",
                    "candidate_support": status,
                    "support_details": json.dumps(support, sort_keys=True),
                })
                for name in SF_NAMES:
                    sf_rows.append({
                        "generator": generator,
                        "candidate": candidate,
                        "sfl_coordinate": name,
                        "baseline_predicted_delta_sfl": f"{baseline['shifts'][name]['delta']:.17g}",
                        "candidate_predicted_delta_sfl": f"{summary['shifts'][name]['delta']:.17g}",
                        "baseline_conditional_sigma": f"{baseline_sigma[name]:.17g}",
                        "candidate_pull_on_baseline_sigma": f"{pulls[name]:.17g}",
                        "candidate_bias_pull_removed": f"{(baseline['shifts'][name]['delta']-summary['shifts'][name]['delta'])/baseline_sigma[name]:.17g}",
                    })

        # Add portability geometry per exact standardized response oracle.
        for candidate in candidate_names[1:]:
            vectors, cosine, one, singular = mode_geometry(
                result_metrics, candidate,
                {g: {name: result_metrics[g]["baseline"]["shifts"][name]["sigma"] for name in SF_NAMES}
                 for g in oracle.GENERATORS},
            )
            for generator in ("MadGraph", "Powheg"):
                geometry_rows.append({
                    "metric": f"SFl_influence_portability_{candidate}_{generator}",
                    "scope": f"baseline-minus-candidate SFl pull movement for {generator}; candidate={candidate}",
                    "weighted_cosine_MG_vs_Powheg": f"{cosine:.17g}",
                    "MG_whitened_norm_squared": f"{np.dot(vectors['MadGraph'], vectors['MadGraph']):.17g}",
                    "Powheg_whitened_norm_squared": f"{np.dot(vectors['Powheg'], vectors['Powheg']):.17g}",
                    "mode1_fraction_of_two_generator_matrix": f"{one:.17g}",
                    "mode2_cumulative_fraction": "1",
                    "singular_value_1": f"{singular[0]:.17g}" if len(singular) else "",
                    "singular_value_2": f"{singular[1]:.17g}" if len(singular)>1 else "",
                    "pooled_covariance_rank": "",
                    "parent_count": 20,
                    "component_factorization": "Candidate movement is source-level only; no exact fit or nuisance-SF correlation",
                })

        # Candidate master rows include prior Z0/Z1/Z2 results and the new V/S split.
        portability = {}
        for candidate in candidate_names[1:]:
            _, cosine, one, _ = mode_geometry(
                result_metrics, candidate,
                {g: {name: result_metrics[g]["baseline"]["shifts"][name]["sigma"] for name in SF_NAMES}
                 for g in oracle.GENERATORS},
            )
            portability[candidate] = (cosine, one)
        for generator in oracle.GENERATORS:
            baseline_row = next(r for r in generator_oracle_rows if r["generator"] == generator and r["candidate"] == "baseline")
            for row in [r for r in generator_oracle_rows if r["generator"] == generator]:
                candidate = row["candidate"]
                cosine, one = portability.get(candidate, ("", ""))
                candidate_rows.append({
                    "topology": "Zll",
                    "generator": generator,
                    "physical_mode": ORACLE_LABELS[candidate],
                    "conditioning": "truth flavour × reconstructed probe pT × exclusive PCBT interval × CvsLight child; V/S use current no-usable-SV sentinel",
                    "affected_SFl_coordinates": row["top_affected_coordinates"],
                    "source_residual_chi2_reduction": row["source_chi2_reduction_vs_baseline"],
                    "SF_driving_residual_chi2_reduction": row["SFl_leverage_chi2_reduction_vs_baseline"],
                    "SF_pull_RMS_before": baseline_row["SFl_bias_pull_rms"],
                    "SF_pull_RMS_after": row["SFl_bias_pull_rms"],
                    "max_SF_uncertainty_ratio": "not_fitted",
                    "max_abs_correlation_mode_SF": "not_fitted",
                    "fit_status_covQual": row["fit_status"],
                    "MG_Powheg_SF_influence_cosine": f"{cosine:.17g}" if cosine != "" else "baseline_not_applicable",
                    "one_mode_fraction_two_generator_SF_matrix": f"{one:.17g}" if one != "" else "",
                    "data_control_handle": "CvsLight and probe SV mass templates exist in data; independent control constraint not established",
                    "interpretation": "source-level total-preserving oracle; exact fit, injection, precision, and data-control gates not passed",
                    "decision": "rejected_as_portable" if candidate == "Z1_child_migration" else "inconclusive_no_promotion",
                    "candidate_support": row["candidate_support"],
                })

        # Baseline source-level SF pull vectors and candidate-corrected pulls.
        for generator in oracle.GENERATORS:
            baseline = result_metrics[generator]["baseline"]
            for name in SF_NAMES:
                for candidate in candidate_names:
                    summary = result_metrics[generator][candidate]
                    sigma = baseline["shifts"][name]["sigma"]
                    sf_rows.append({
                        "generator": generator,
                        "candidate": f"{candidate}_baseline_pull_vector",
                        "sfl_coordinate": name,
                        "baseline_predicted_delta_sfl": f"{baseline['shifts'][name]['delta']:.17g}",
                        "candidate_predicted_delta_sfl": f"{summary['shifts'][name]['delta']:.17g}",
                        "baseline_conditional_sigma": f"{sigma:.17g}",
                        "candidate_pull_on_baseline_sigma": f"{summary['shifts'][name]['delta']/sigma:.17g}",
                        "candidate_bias_pull_removed": f"{(baseline['shifts'][name]['delta']-summary['shifts'][name]['delta'])/sigma:.17g}",
                    })

        # Save input details and summary metrics; output files are exclusive-create.
        write_csv(RESULTS / "ZLL_JOINT_RESPONSE_GEOMETRY.csv", geometry_rows)
        write_csv(RESULTS / "ZLL_JOINT_RESPONSE_CELLS.csv", joint_rows)
        write_csv(RESULTS / "ZLL_JOINT_RESPONSE_SUPPORT.csv", support_rows)
        write_csv(RESULTS / "ZLL_JOINT_RESPONSE_SF_COORDINATES.csv", sf_rows)
        write_csv(RESULTS / "ZLL_JOINT_RESPONSE_CANDIDATE_TABLE.csv", candidate_rows)

        # Produce concise plots for the calibration-sensitive parent and SF movement.
        _, joint_cos, joint_one, _ = mode_geometry(
            result_metrics, "Z1_plus_Z2",
            {g: {name: result_metrics[g]["baseline"]["shifts"][name]["sigma"] for name in SF_NAMES}
             for g in oracle.GENERATORS},
        )
        make_plots(groups, sf_rows, full_mode_vectors)

        provenance = {
            "campaign": str(CAMPAIGN),
            "input_root_sha256": actual_hashes,
            "input_lineage_csv": str(lineage),
            "input_histograms": "exact fit-facing GN2v01 staged ROOTs; CvsLight children and 3 fit-native mass states; all inputs passed existing exact child-parent SumW/Sumw2 closure",
            "parents": "truth flavour × probe pT [low,high) × normal exclusive PCBT interval; C children crossed with mass states",
            "mass_states": {"no_usable_sv": "[-1000,0) MeV sentinel from jet_Zll_probe_SV_mass_NOSYS using svMassFromIndexStoredInColumn and isValidSVMass(mass>0 finite)", "sv_low": "[0,3000) MeV", "sv_high": "[3000,6000] MeV"},
            "covariance": "independent weighted-bin Sumw2 propagated through parent normalization; pooled block-diagonal average of MG and Powheg residual covariances; no covariance across parent groups",
            "fit_influence": "existing source-level diagonal-Sumw2 linear screen with all 12 Norm_Zll and other 19 SFl directions profiled; not exact TREx Fisher or exact fit",
            "covariance_weighted_cosine": geometry_rows[0]["weighted_cosine_MG_vs_Powheg"],
            "covariance_weighted_one_mode_fraction": geometry_rows[0]["mode1_fraction_of_two_generator_matrix"],
            "joint_oracle_SF_influence_cosine": f"{joint_cos:.17g}",
            "joint_oracle_SF_influence_one_mode_fraction": f"{joint_one:.17g}",
            "exact_fit_performed_for_new_V_or_S_candidates": False,
            "script_sha256": sha256(Path(__file__).resolve()),
        }
        output = RESULTS / "ZLL_JOINT_RESPONSE_PROVENANCE.json"
        if output.exists():
            raise FileExistsError(f"Refusing to overwrite {output}")
        output.write_text(json.dumps(provenance, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(json.dumps({
            "parents": len(group_keys),
            "cells": len(joint_rows),
            "covariance_cosine": geometry_rows[0]["weighted_cosine_MG_vs_Powheg"],
            "covariance_one_mode_fraction": geometry_rows[0]["mode1_fraction_of_two_generator_matrix"],
            "SF_influence_cosine_full_joint": f"{joint_cos:.8g}",
            "SF_influence_one_mode_fraction_full_joint": f"{joint_one:.8g}",
            "outputs": [str(path) for path in outputs],
            "plots": [str(PLOTS / "ZLL_JOINT_RESPONSE_WP90_85_60_140.png"), str(PLOTS / "ZLL_SFL_JOINT_RESPONSE_PULLS.png")],
        }, indent=2))
    finally:
        for root_file in files.values():
            root_file.Close()


if __name__ == "__main__":
    main()
