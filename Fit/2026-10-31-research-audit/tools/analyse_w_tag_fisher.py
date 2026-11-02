#!/usr/bin/env python3
"""Source-level Fisher screen for W tag states and mode-A/SFc separation.

This is deliberately a diagnostic, not a production likelihood. It uses the
full-stat weighted ttbar pre-tag truth parent, exact ordered W-flavour pairs,
rank-1 complements, three disjoint b-tag categories, and explicit nuisance
directions for tag-side pass/fail response and parent rates.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

PAIR_NAMES = ("ll", "lc", "lb", "cl", "cc", "cb", "bl", "bc", "bb")
LCL = (0, 1, 3)
RATE_CLASSES = ((0, 1, 3), (2,), (6,))
CHARM_W1 = (3, 4, 5)
CHARM_W2 = (1, 4, 7)


def group_flavour_templates(array: np.ndarray) -> np.ndarray:
    """T[g,pT1,pT2,r1,r2,pair,bLepFlav,bHadFlav]."""
    source = array[1:5, 1:5, 2:8, 2:8, :, :, :, :, :, :]
    by_b_rank = source.transpose(4, 5, 0, 1, 2, 3, 6, 7, 8, 9)
    b_lep_rank = np.arange(8) - 1
    b_had_rank = np.arange(8) - 1
    b_lep_valid = (b_lep_rank >= 1) & (b_lep_rank <= 6)
    b_had_valid = (b_had_rank >= 1) & (b_had_rank <= 6)
    b_lep_pass85 = b_lep_rank >= 3
    b_had_pass77 = b_had_rank >= 4
    masks = (
        np.outer(b_lep_valid & b_lep_pass85, b_had_valid & b_had_pass77),
        np.outer(b_lep_valid & b_lep_pass85, b_had_valid & ~b_had_pass77),
        np.outer(b_lep_valid & ~b_lep_pass85, b_had_valid & b_had_pass77),
    )
    return np.stack([by_b_rank[mask].sum(axis=(0, 8)) for mask in masks])


def templates_from_flavours(flavour_templates: np.ndarray) -> np.ndarray:
    return flavour_templates.sum(axis=(-1, -2))


def mode_a_derivative(templates: np.ndarray, groups: tuple[int, ...]) -> np.ndarray:
    """Global ll <-> lc/cl log-odds mode conserving total across selected tag groups."""
    out = np.zeros_like(templates)
    source = templates[list(groups)]
    lcl = source[..., list(LCL)].sum(axis=-1)
    one = source[..., [1, 3]].sum(axis=-1)
    lcl_total = lcl.sum(axis=(0, 3, 4))
    one_total = one.sum(axis=(0, 3, 4))
    f = np.divide(one_total, lcl_total, out=np.zeros((4, 4), dtype=float), where=lcl_total > 0)
    for g in groups:
        source = templates[g]
        for i in range(4):
            for j in range(4):
                out[g, i, j, :, :, 0] = -f[i, j] * source[i, j, :, :, 0]
                out[g, i, j, :, :, 1] = (1.0 - f[i, j]) * source[i, j, :, :, 1]
                out[g, i, j, :, :, 3] = (1.0 - f[i, j]) * source[i, j, :, :, 3]
    return out


def charm_efficiencies(flavour_templates: np.ndarray) -> np.ndarray:
    """Return epsilon[tag group,W role,pT group,physical rank 1..6]."""
    efficiency = np.zeros((3, 2, 4, 6), dtype=float)
    for g in range(3):
        source = flavour_templates[g]
        for leg, pair_indices in ((0, CHARM_W1), (1, CHARM_W2)):
            charm = np.take(source, pair_indices, axis=4)
            if leg == 0:
                counts = charm.sum(axis=(1, 3, 4, 5, 6))  # pT1, W1 rank
            else:
                counts = charm.sum(axis=(0, 2, 4, 5, 6))  # pT2, W2 rank
            totals = counts.sum(axis=1, keepdims=True)
            if np.any(totals <= 0):
                raise ValueError(f"no true-charm support for tag group {g}, W leg {leg} in a pT bin")
            efficiency[g, leg] = counts / totals
    if not np.all(np.isfinite(efficiency)) or np.any(efficiency < 0) or np.any(efficiency > 1):
        raise ValueError(f"invalid W charm efficiency vector: {efficiency}")
    if np.any(efficiency[:, :, :, 0] <= 0):
        raise ValueError("rank-1 true-charm efficiency is zero; AntiSF derivative undefined")
    return efficiency


def charm_sf_derivatives(flavour_templates: np.ndarray, templates: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Derivatives for SFc ranks 2..6 in four pT bins, with rank-1 AntiSF."""
    efficiency = charm_efficiencies(flavour_templates)
    out = np.zeros(templates.shape + (20,), dtype=np.float64)
    pair_flavours = [(p // 3, p % 3) for p in range(9)]
    for g in range(3):
        for i in range(4):
            for j in range(4):
                for r1 in range(6):
                    rank1 = r1 + 1
                    for r2 in range(6):
                        rank2 = r2 + 1
                        for pair, (f1, f2) in enumerate(pair_flavours):
                            weight = templates[g, i, j, r1, r2, pair]
                            if weight == 0:
                                continue
                            for pt, rank, flavour, leg in ((i, rank1, f1, 0), (j, rank2, f2, 1)):
                                if flavour != 1:
                                    continue
                                for explicit_rank in range(2, 7):
                                    coordinate = pt * 5 + explicit_rank - 2
                                    if rank == explicit_rank:
                                        coefficient = 1.0
                                    elif rank == 1:
                                        coefficient = -efficiency[g, leg, pt, explicit_rank - 1] / efficiency[g, leg, pt, 0]
                                    else:
                                        coefficient = 0.0
                                    out[g, i, j, r1, r2, pair, coordinate] += weight * coefficient
    return out, efficiency


def tag_side_efficiencies(array: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Pass efficiencies by truth flavour, including both-fail source events."""
    source = array[1:5, 1:5, 2:8, 2:8, :, :, :, :, :, :]
    b_lep = source.sum(axis=(0, 1, 2, 3, 5, 6, 8, 9))  # bLep rank, flavour
    b_had = source.sum(axis=(0, 1, 2, 3, 4, 6, 7, 9))  # bHad rank, flavour
    if np.any(b_lep.sum(axis=0) <= 0) or np.any(b_had.sum(axis=0) <= 0):
        raise ValueError("missing b-leg truth-flavour denominator in pre-tag input")
    b_lep_valid = b_lep[2:8, :]
    b_had_valid = b_had[2:8, :]
    if np.any(b_lep_valid.sum(axis=0) <= 0) or np.any(b_had_valid.sum(axis=0) <= 0):
        raise ValueError("missing valid-rank denominator for tag-side response")
    eps_lep = b_lep[4:8, :].sum(axis=0) / b_lep_valid.sum(axis=0)  # rank >=3: pass85
    eps_had = b_had[5:8, :].sum(axis=0) / b_had_valid.sum(axis=0)  # rank >=4: pass77
    if not np.all(np.isfinite(eps_lep)) or not np.all(np.isfinite(eps_had)):
        raise ValueError("non-finite tag-side efficiency")
    if np.any(eps_lep <= 0) or np.any(eps_lep >= 1) or np.any(eps_had <= 0) or np.any(eps_had >= 1):
        raise ValueError(f"tag-side efficiency outside (0,1): bLep={eps_lep}, bHad={eps_had}")
    return eps_lep, eps_had


def tag_sentinel_audit(array: np.ndarray) -> dict[str, float]:
    """Quantify invalid -1/0 b-role ranks separately from physical pass/fail."""
    source = array[1:5, 1:5, 2:8, 2:8, :, :, :, :, :, :]
    by_rank = source.transpose(4, 5, 0, 1, 2, 3, 6, 7, 8, 9)
    invalid_lep = float(by_rank[:2].sum())
    invalid_had = float(by_rank[:, :2].sum())
    both_invalid = float(by_rank[:2, :2].sum())
    total = float(source.sum())
    either_invalid = invalid_lep + invalid_had - both_invalid
    return {
        "pretag_sumw_in_fitted_W_pT_and_physical_W_rank_domain": total,
        "bLep_rank_-1_or_0_sumw": invalid_lep,
        "bHad_rank_-1_or_0_sumw": invalid_had,
        "both_invalid_sumw": both_invalid,
        "either_invalid_sumw": either_invalid,
        "either_invalid_fraction": either_invalid / total if total > 0 else float("nan"),
        "physical_bleg_rank_denominator_sumw": total - either_invalid,
    }


def tag_response_derivatives(flavour_templates: np.ndarray, eps_lep: np.ndarray,
                             eps_had: np.ndarray) -> np.ndarray:
    """Derivatives for aggregate pass-efficiency responses per leg/flavour."""
    out = np.zeros(flavour_templates.shape[:-2] + (6,), dtype=np.float64)
    lep_pass = (True, True, False)
    had_pass = (True, False, True)
    for g in range(3):
        a = flavour_templates[g]
        for f in range(3):
            lcoef = 1.0 if lep_pass[g] else -eps_lep[f] / (1.0 - eps_lep[f])
            hcoef = 1.0 if had_pass[g] else -eps_had[f] / (1.0 - eps_had[f])
            out[g, ..., f] = lcoef * np.take(a, f, axis=-2).sum(axis=-1)
            out[g, ..., 3 + f] = hcoef * np.take(a, f, axis=-1).sum(axis=-1)
    return out


def fisher_screen(flavour_templates: np.ndarray, sf_derivatives: np.ndarray,
                  tag_derivatives: np.ndarray,
                  variance_templates: np.ndarray, groups: tuple[int, ...],
                  sf_prior_sigma: float | None,
                  tag_prior_sigmas: tuple[float, float, float]) -> dict:
    templates = templates_from_flavours(flavour_templates)
    selected = templates[list(groups)].copy()
    variance = templates_from_flavours(variance_templates)[list(groups)].copy()
    dsf_all = sf_derivatives[list(groups)].copy()
    dtheta = mode_a_derivative(templates, groups)[list(groups)].copy()
    dtag = tag_derivatives[list(groups)].copy()
    mu_grid = selected.sum(axis=-1)
    if np.any(~np.isfinite(mu_grid)):
        raise ValueError("non-finite expected source cell")
    # Keep all six physical W ranks. Merge any signed-MC negative cell into
    # its most populated adjacent W-rank neighbour, applying the identical
    # map to the mean, all derivatives, and SumW2 for each generator.
    merged = []
    for source_cell in [tuple(int(v) for v in row) for row in np.argwhere(mu_grid < 0)]:
        g, i, j, r1, r2 = source_cell
        neighbours = [(g, i, j, rr1, rr2) for rr1, rr2 in
                      ((r1 - 1, r2), (r1 + 1, r2), (r1, r2 - 1), (r1, r2 + 1))
                      if 0 <= rr1 < 6 and 0 <= rr2 < 6 and mu_grid[g, i, j, rr1, rr2] > 0]
        if not neighbours:
            raise ValueError(f"negative expected bin has no positive adjacent W-rank cell: {source_cell}")
        target_cell = max(neighbours, key=lambda cell: mu_grid[cell])
        for array in (selected, variance, dsf_all, dtheta, dtag):
            array[target_cell] += array[source_cell]
            array[source_cell] = 0.0
        merged.append({"source": list(source_cell), "target": list(target_cell), "before": float(mu_grid[source_cell])})
        mu_grid[target_cell] += mu_grid[source_cell]
        mu_grid[source_cell] = 0.0
    mu = selected.sum(axis=-1).reshape(-1)
    variance = variance.sum(axis=-1).reshape(-1)
    if np.any(~np.isfinite(mu)) or np.any(mu < 0):
        raise ValueError(f"invalid expected Poisson cells after documented merges: min={mu.min()}")
    keep = mu > 0
    mu, variance = mu[keep], variance[keep]
    dsf = dsf_all.sum(axis=-2).reshape((-1, 20))[keep]
    dtheta = dtheta.sum(axis=-1).reshape(-1)[keep]
    dtag = dtag.sum(axis=-2).reshape((-1, 6))[keep]

    target_index = 2 * 5 + 4  # SFc, rank 6, pT 60-140
    main = np.column_stack((dsf[:, target_index], dtheta))
    nuisances = [dsf[:, i] for i in range(20) if i != target_index]
    prior_precision = [0.0] * 19
    nuisances.extend([dtag[:, i] for i in range(6)])
    prior_precision.extend([1.0 / s**2 for s in tag_prior_sigmas] * 2)

    # Profile shared parent rates: Norm_W_lcl, Norm_W_lb, Norm_W_bl per W pT pair.
    norm_columns = []
    for i in range(4):
        for j in range(4):
            for pair_class in RATE_CLASSES:
                col = np.zeros_like(selected)
                for pair in pair_class:
                    col[:, i, j, :, :, pair] = selected[:, i, j, :, :, pair]
                norm_columns.append(col.sum(axis=-1).reshape(-1)[keep])
    nuisances.extend(norm_columns)
    prior_precision.extend([0.0] * len(norm_columns))
    nuisance = np.column_stack(nuisances)
    nonzero = np.linalg.norm(nuisance, axis=0) > 0
    nuisance = nuisance[:, nonzero]
    prior = np.asarray(prior_precision)[nonzero]
    # Expected data Poisson variance plus finite weighted-MC template variance.
    weight = 1.0 / (mu + np.maximum(variance, 0.0))
    jmat = np.column_stack((main, nuisance))
    fisher = jmat.T @ (weight[:, None] * jmat)
    profiled = fisher[:2, :2]
    if nuisance.shape[1]:
        cross, nn = fisher[:2, 2:], fisher[2:, 2:]
        nn = nn + np.diag(prior)
        profiled = profiled - cross @ np.linalg.pinv(nn, rcond=1e-10) @ cross.T
    if sf_prior_sigma is not None:
        profiled[0, 0] += 1.0 / sf_prior_sigma**2
    eigenvalues, eigenvectors = np.linalg.eigh(profiled)
    threshold = max(float(eigenvalues[-1]), 1.0) * 1e-10
    null = eigenvalues <= threshold
    null_projection = np.sum(eigenvectors[:, null] ** 2, axis=1) if np.any(null) else np.zeros(2)
    if np.any(null):
        covariance = np.linalg.pinv(profiled, rcond=1e-10)
        sigma_sf = float("inf") if null_projection[0] > 1e-6 else float(np.sqrt(max(covariance[0, 0], 0.0)))
        sigma_theta = float("inf") if null_projection[1] > 1e-6 else float(np.sqrt(max(covariance[1, 1], 0.0)))
        rho = None
    else:
        covariance = np.linalg.inv(profiled)
        sigma_sf = float(np.sqrt(max(covariance[0, 0], 0.0)))
        sigma_theta = float(np.sqrt(max(covariance[1, 1], 0.0)))
        denominator = np.sqrt(max(covariance[0, 0] * covariance[1, 1], 0.0))
        rho = float(covariance[0, 1] / denominator) if denominator else None
    return {
        "groups": list(groups),
        "n_cells": int(keep.sum()),
        "nuisance_rank": int(np.linalg.matrix_rank(nuisance)),
        "profiled_fisher": profiled.tolist(),
        "sigma_SFc65_60_140": sigma_sf,
        "sigma_thetaA": sigma_theta,
        "rho_thetaA_SFc": rho,
        "profiled_eigenvalues": eigenvalues.tolist(),
        "profiled_null_projection": null_projection.tolist(),
        "identifiable_main_pair": not bool(np.any(null)),
        "merged_negative_cells": merged,
        "profiled_derivative_cosine": float(profiled[0, 1] / np.sqrt(profiled[0, 0] * profiled[1, 1])) if profiled[0, 0] > 0 and profiled[1, 1] > 0 else None,
        "sf_prior_sigma": sf_prior_sigma,
        "btag_efficiency_prior_sigmas": {"light": tag_prior_sigmas[0], "c": tag_prior_sigmas[1], "b": tag_prior_sigmas[2]},
        "finite_mc_variance_included": True,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("input", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--sf-prior-sigma", type=float, default=0.20,
                        help="illustrative common prior for all other SFc coordinates; 0 disables")
    parser.add_argument("--tag-prior-b", type=float, default=0.02)
    parser.add_argument("--tag-prior-c", type=float, default=0.20)
    parser.add_argument("--tag-prior-light", type=float, default=0.05)
    args = parser.parse_args()
    with np.load(args.input) as data:
        sumw = data["sumw"]
        sumw2 = data["sumw2"]

    flavour_templates = group_flavour_templates(sumw)
    templates = templates_from_flavours(flavour_templates)
    sf_derivatives, charm_eff = charm_sf_derivatives(flavour_templates, templates)
    eps_lep, eps_had = tag_side_efficiencies(sumw)
    tag_derivatives = tag_response_derivatives(flavour_templates, eps_lep, eps_had)
    variance_flavours = group_flavour_templates(sumw2)
    prior = None if args.sf_prior_sigma <= 0 else args.sf_prior_sigma
    # Flavor axis is light, charm, bottom.
    tag_priors = (args.tag_prior_light, args.tag_prior_c, args.tag_prior_b)

    # Deterministic algebra checks: mode A must preserve ll+lc+cl and retain
    # ordered lc/cl responses; rank-1 complements must conserve each role's
    # exclusive PCBT probability for realistic non-unity vectors.
    ll, lc, cl = 50.0, 20.0, 30.0
    frac = (lc + cl) / (ll + lc + cl)
    deriv = (-frac * ll, (1.0 - frac) * lc, (1.0 - frac) * cl)
    if abs(sum(deriv)) > 1e-12 or abs(deriv[1] / lc - deriv[2] / cl) > 1e-12:
        raise AssertionError("ordered W mode-A derivative failed its parent-conservation toy")
    rng = np.random.default_rng(5182026)
    for row in charm_eff.reshape(-1, 6):
        sf = rng.uniform(0.85, 1.15, size=5)
        r1 = (1.0 - row[1:] @ sf) / row[0]
        if r1 < 0 or abs(row[0] * r1 + row[1:] @ sf - 1.0) > 2e-14:
            raise AssertionError("random non-unity PCBT response failed probability conservation")

    out = {
        "input": str(args.input),
        "interpretation": "weighted source-level ttbar Fisher screen, not a production likelihood or final W decision",
        "rank_definition": "physical ranks 1-6 only; bLep pass85 rank>=3; bHad pass77 rank>=4; -1/0 sentinels excluded from G0/G1/G2 and reported separately",
        "ordered_pair_order": list(PAIR_NAMES),
        "thetaA_definition": "per W-pT-pair, log-odds ll <-> lc+cl across selected tag groups, preserving the combined ll+lc+cl parent total",
        "sf_coordinate": "shared SFc rank6 (65-0), W pT 60-140; all other 19 explicit SFc coordinates profiled",
        "charm_efficiency_by_leg_pT_rank1_to6": charm_eff.tolist(),
        "btag_pass_efficiency_by_flavour": {"bLep85": eps_lep.tolist(), "bHad77": eps_had.tolist()},
        "invalid_sentinel_audit": tag_sentinel_audit(sumw),
        "approximations": [
            "b-leg pT is absent from this parent; tag-side SF response is represented by normalized aggregate pass/fail efficiency derivatives per role and flavour",
            "illustrative Gaussian priors: b 2%, c 20%, light 5%; replace with electron/Z posterior in production Fisher",
            "other-SFc prior is uniform across explicit coordinates when enabled; it is not a measured final-Z covariance",
            "weighted MC covariance approximated as Poisson data variance plus summed template SumW2",
            "all six W ranks are retained; any negative signed-MC cell is merged only with its most-populated adjacent W-rank neighbour, using the same map for means, derivatives, and SumW2",
            "backgrounds outside ttbar are omitted",
        ],
        "G0_only_W_fisher": fisher_screen(flavour_templates, sf_derivatives, tag_derivatives,
                                           variance_flavours, (0,), prior, tag_priors),
        "G0_G1_G2_W_fisher": fisher_screen(flavour_templates, sf_derivatives, tag_derivatives,
                                             variance_flavours, (0, 1, 2), prior, tag_priors),
        "category_yields": [],
    }
    for group, name in enumerate(("G0_bLep85_bHad77", "G1_bLep85_bHadFail", "G2_bLepFail_bHad77")):
        pair_yields = templates[group].sum(axis=(0, 1, 2, 3))
        total = float(pair_yields.sum())
        one_charm = float(pair_yields[1] + pair_yields[3])
        b_pair = float(pair_yields[[2, 5, 6, 7, 8]].sum())
        out["category_yields"].append({
            "category": name,
            "sumw": total,
            "lc_cl_fraction": one_charm / total if total else None,
            "b_containing_W_pair_fraction": b_pair / total if total else None,
            "ordered_pair_sumw": pair_yields.tolist(),
        })
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
