#!/usr/bin/env python3
"""Compare Sherpa and Herwig W conditional-mSV directions in shared templates.

Run from Fit/ after sourcing setup.sh. The comparison uses normalized
jet_bLep_SV_mass pTSplits templates in the retained exact configurations. It
is a commonality test for the fitted candidate direction, not a fixed-2W truth
test; the generator comparisons use Pythia-SL (full minus fixed dilepton) for
Sherpa and full Pythia for Herwig, as in their accepted settings.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path
import sys

import numpy as np


CAMPAIGN = Path(__file__).resolve().parents[1]
FIT_DIR = CAMPAIGN.parent
TOOL_DIR = FIT_DIR / "2026-10-16-corrected-sherpa-closure" / "tools"
sys.path.insert(0, str(TOOL_DIR))
import build_ttbar_wpair_diagnostics as diagnostics

OUTPUT = CAMPAIGN / "results" / "TTBAR_W_COMMON_MODE_TEMPLATE_ANALYSIS.csv"
MIN_NEFF = 5.0


def normalized_shape(values: list[float], variances: list[float]):
    x = np.asarray(values, dtype=float)
    v = np.asarray(variances, dtype=float)
    total = float(x.sum())
    total_var = float(v.sum())
    if not math.isfinite(total) or not math.isfinite(total_var) or total <= 0.0 or total_var < 0.0:
        return None
    q = x / total
    jac = (np.eye(len(q)) - q[:, None] * np.ones((1, len(q)))) / total
    cov = jac @ np.diag(v) @ jac.T
    neff = total * total / total_var if total_var > 0.0 else math.inf
    return q, cov, neff


def load_study(study: dict):
    args = diagnostics._args(study["settings"])
    templates = diagnostics._load_templates(study["config"], args)
    source = diagnostics._source_templates(templates, args, study)
    print(f"Loaded {study['generator_comparison']}: {len(source)} templates", flush=True)
    return source


def main() -> None:
    if OUTPUT.exists():
        raise FileExistsError(f"Refusing to overwrite W template-mode result: {OUTPUT}")
    studies = {study["generator_comparison"]: study for study in diagnostics.GENERATOR_STUDIES}
    sherpa = load_study(studies["Sherpa_SL_to_Pythia_SL"])
    herwig = load_study(studies["Herwig_full_to_Pythia_full"])
    common_keys = sorted(set(sherpa) & set(herwig), key=lambda k: (k[0][0][0], k[0][1][0], k[1], k[2]))
    support = []
    shapes = {}
    for key in common_keys:
        item_s = sherpa[key]
        item_h = herwig[key]
        states = {
            "Sherpa": normalized_shape(*item_s["nominal"]),
            "Pythia_SL": normalized_shape(*item_s["alternative"]),
            "Herwig": normalized_shape(*item_h["nominal"]),
            "Pythia_full": normalized_shape(*item_h["alternative"]),
        }
        if any(value is None for value in states.values()):
            continue
        if len({len(value[0]) for value in states.values()}) != 1:
            raise RuntimeError(f"Incompatible W conditional-mSV binning in template key {key}")
        if min(value[2] for value in states.values()) < MIN_NEFF:
            continue
        support.append(key)
        shapes[key] = states

    g_ss = g_hh = g_sh = 0.0
    eu_ss = eu_hh = eu_sh = 0.0
    chi_s = chi_h = 0.0
    rank_total = 0
    bins_total = 0
    min_neff = math.inf
    for key in support:
        states = shapes[key]
        q_s, c_s, n_s = states["Sherpa"]
        q_ps, c_ps, n_ps = states["Pythia_SL"]
        q_h, c_h, n_h = states["Herwig"]
        q_ph, c_ph, n_ph = states["Pythia_full"]
        d_s = q_s - q_ps
        d_h = q_h - q_ph
        cv_s = c_s + c_ps
        cv_h = c_h + c_ph
        cv_pool = 0.5 * (cv_s + cv_h)
        inv_s = np.linalg.pinv(cv_s, rcond=1.0e-10, hermitian=True)
        inv_h = np.linalg.pinv(cv_h, rcond=1.0e-10, hermitian=True)
        inv_pool = np.linalg.pinv(cv_pool, rcond=1.0e-10, hermitian=True)
        g_ss += float(d_s @ inv_pool @ d_s)
        g_hh += float(d_h @ inv_pool @ d_h)
        g_sh += float(d_s @ inv_pool @ d_h)
        chi_s += float(d_s @ inv_s @ d_s)
        chi_h += float(d_h @ inv_h @ d_h)
        eu_ss += float(d_s @ d_s)
        eu_hh += float(d_h @ d_h)
        eu_sh += float(d_s @ d_h)
        eigenvalues = np.linalg.eigvalsh(cv_pool)
        rank_total += int(np.count_nonzero(eigenvalues > max(float(eigenvalues.max()), 1.0) * 1.0e-10))
        bins_total += len(d_s)
        min_neff = min(min_neff, n_s, n_ps, n_h, n_ph)

    cosine = g_sh / math.sqrt(g_ss * g_hh) if g_ss > 0.0 and g_hh > 0.0 else ""
    euclidean_cosine = eu_sh / math.sqrt(eu_ss * eu_hh) if eu_ss > 0.0 and eu_hh > 0.0 else ""
    gram = np.asarray([[g_ss, g_sh], [g_sh, g_hh]], dtype=float)
    gram_eig = np.linalg.eigvalsh(gram)
    pca_fraction = float(gram_eig[-1] / gram_eig.sum()) if gram_eig.sum() > 0.0 else ""
    row = {
        "analysis": "conditional jet_bLep_SV_mass template-shape difference mode",
        "common_template_groups": len(support), "common_histogram_bins": bins_total,
        "effective_covariance_rank": rank_total,
        "minimum_Neff_across_Sherpa_PythiaSL_Herwig_PythiaFull": min_neff if support else "",
        "common_support_rule": f"same pT-cell/pair/histogram key; all four normalized templates Neff >= {MIN_NEFF:g}; positive integral",
        "covariance_weighted_cosine_Sherpa_vs_Herwig": cosine,
        "unweighted_cosine_Sherpa_vs_Herwig": euclidean_cosine,
        "Sherpa_shape_chi2_vs_PythiaSL": chi_s if support else "",
        "Herwig_shape_chi2_vs_PythiaFull": chi_h if support else "",
        "Sherpa_shape_chi2_per_effective_rank": chi_s / max(rank_total, 1) if support else "",
        "Herwig_shape_chi2_per_effective_rank": chi_h / max(rank_total, 1) if support else "",
        "whitened_two_difference_leading_mode_fraction": pca_fraction,
        "metric": "per-template normalized Sumw shapes; full delta-method Sumw2 covariance; block-diagonal pooled metric; independent comparison covariance approximation",
        "generator_inputs": "Sherpa templates vs Pythia full-minus-fixed dilepton; Herwig templates vs full Pythia; common keys and support only",
        "scope": "tests commonality of the fitted conditional-shape direction; does not condition on event-level M=2W or hard-process 0c/1c truth",
    }
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(row))
        writer.writeheader()
        writer.writerow(row)
    print(
        f"Wrote {OUTPUT}; common groups={len(support)}, covariance cosine={cosine}, "
        f"Euclidean cosine={euclidean_cosine}", flush=True
    )


if __name__ == "__main__":
    main()
