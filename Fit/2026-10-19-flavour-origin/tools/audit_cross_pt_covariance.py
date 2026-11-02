#!/usr/bin/env python3
"""Independent audit of the cross-pT covariance follow-up (read-only on all inputs).

Everything is recomputed from the saved residual vectors and covariance matrices with
code that does not import analyse_light_topology_covariance.py:

  A. zero-vector chi2 and GLS constant-offset fit for light 90-85 (e, mu, combined;
     observed and q/g-matched) compared with LIGHT_90_85_TESTS.csv;
  B. diagonal-only (v12 convention) against full-covariance results, to measure how much
     the cross-pT terms actually matter;
  C. per-PCBT coherent-offset significance from PCBT_FULL_COVARIANCE.csv and a Monte Carlo
     trials-aware p-value (minimum local p over the PCBT intervals that have supported
     matched points), drawn from the full null covariance;
  D. observed-residual variance split between the ttbar side and the Zll side, and the
     implied e/mu residual correlation through the shared Zll reference.

Run from Fit/ after `source setup.sh`:
    python 2026-10-19-flavour-origin/tools/audit_cross_pt_covariance.py
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm

CAMPAIGN = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10")
COV = CAMPAIGN / "covariance_followup"
OUT = CAMPAIGN / "plots/final_v13/TABLES"
PT = (20.0, 40.0, 60.0, 140.0)
REGIONS = ("e", "mu", "combined")
RNG = np.random.default_rng(20261029)


def gls_constant(r, V):
    """Zero-vector chi2 and GLS constant offset using a plain Cholesky solve."""
    L = np.linalg.cholesky(V)
    one = np.ones_like(r)
    Vi_r = np.linalg.solve(V, r)
    Vi_1 = np.linalg.solve(V, one)
    chi_zero = float(r @ Vi_r)
    mu = float(one @ Vi_r) / float(one @ Vi_1)
    var = 1.0 / float(one @ Vi_1)
    res = r - mu
    chi_const = float(res @ np.linalg.solve(V, res))
    return dict(chi_zero=chi_zero, ndof=len(r), p_zero=float(chi2.sf(chi_zero, len(r))),
                mu=mu, mu_err=math.sqrt(var), z=mu / math.sqrt(var),
                p_mu=float(2 * norm.sf(abs(mu) / math.sqrt(var))),
                chi_const=chi_const, p_const=float(chi2.sf(chi_const, len(r) - 1)) if len(r) > 1 else math.nan,
                cond=float(np.linalg.cond(V)), cholesky_ok=bool(np.all(np.isfinite(L))))


def block(res, covtab, region, stage):
    r = res[res.region == region]
    col = "observed_residual_pct" if stage == "observed" else "matched_residual_pct"
    sup = "observed_support_status" if stage == "observed" else "matched_support_status"
    r = r[r[sup] == "VALID"].sort_values("pt_low")
    pts = list(r.pt_low)
    c = covtab[(covtab.region == region) & (covtab.stage == stage)]
    V = np.zeros((len(pts), len(pts)))
    for i, a in enumerate(pts):
        for j, b in enumerate(pts):
            v = c[(c.pt_i_low == a) & (c.pt_j_low == b)].covariance_pct2
            assert len(v) == 1, (region, stage, a, b, len(v))
            V[i, j] = v.iloc[0]
    return pts, r[col].to_numpy(float), V


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    res = pd.read_csv(COV / "LIGHT_90_85_RESIDUALS.csv")
    covt = pd.read_csv(COV / "LIGHT_90_85_COVARIANCE.csv")
    saved = pd.read_csv(COV / "LIGHT_90_85_TESTS.csv")

    # ---- A + B ------------------------------------------------------------------------------
    rows = []
    for region in REGIONS:
        for stage in ("observed", "matched"):
            pts, r, V = block(res, covt, region, stage)
            full = gls_constant(r, V)
            diag = gls_constant(r, np.diag(np.diag(V)))
            sv = saved[(saved.region == region) & (saved.stage == stage)]
            zero = sv[sv.test == "zero_vector"].iloc[0]
            const = sv[sv.test == "constant_offset"].iloc[0]
            # symmetry / PSD / diagonal-vs-residual-error closure
            offdiag = V - np.diag(np.diag(V))
            err = res[(res.region == region)]
            err = err[err["observed_support_status" if stage == "observed" else "matched_support_status"] == "VALID"]
            err = err.sort_values("pt_low")["observed_error_pct" if stage == "observed" else "matched_error_pct"].to_numpy(float)
            row = dict(region=region, stage=stage, n_pt=len(pts),
                       chi2_full=full["chi_zero"], p_zero_full=full["p_zero"],
                       mu_full=full["mu"], mu_err_full=full["mu_err"], p_mu_full=full["p_mu"],
                       chi2_const_full=full["chi_const"], p_const_full=full["p_const"],
                       chi2_diag=diag["chi_zero"], p_zero_diag=diag["p_zero"],
                       mu_diag=diag["mu"], mu_err_diag=diag["mu_err"], p_mu_diag=diag["p_mu"],
                       max_abs_offdiag_correlation=float(np.max(np.abs(offdiag) / np.sqrt(np.outer(np.diag(V), np.diag(V))))),
                       saved_chi2=float(zero.chi2), saved_p_zero=float(zero.p_value),
                       saved_mu=float(const.mu_pct), saved_mu_err=float(const.mu_error_pct),
                       saved_p_mu=float(const.mu_p_value),
                       diff_chi2=full["chi_zero"] - float(zero.chi2),
                       diff_mu=full["mu"] - float(const.mu_pct),
                       diff_mu_err=full["mu_err"] - float(const.mu_error_pct),
                       symmetry=float(np.max(np.abs(V - V.T))),
                       min_eigenvalue=float(np.min(np.linalg.eigvalsh(V))),
                       diag_vs_residual_error=float(np.max(np.abs(np.sqrt(np.diag(V)) - err))))
            rows.append(row)
    audit = pd.DataFrame(rows)
    tol = dict(diff_chi2=1e-6, diff_mu=1e-6, diff_mu_err=1e-6)
    for k, t in tol.items():
        if not audit[k].abs().max() < t:
            raise SystemExit(f"independent recomputation disagrees with saved tests: {k} "
                             f"max {audit[k].abs().max():.3e}\n{audit}")
    if not (audit.symmetry.max() < 1e-12 and audit.min_eigenvalue.min() > 0
            and audit.diag_vs_residual_error.max() < 1e-6):
        raise SystemExit(f"covariance structure check failed\n{audit}")
    audit.to_csv(OUT / "COVARIANCE_AUDIT_LIGHT_90_85.csv", index=False)

    # ---- C: PCBT scan, per-interval offsets and trials-aware p --------------------------------
    pc = pd.read_csv(COV / "PCBT_GLOBAL_SUMMARY.csv")
    pc = pc[(pc.record_type == "point") & (pc.region == "combined")]
    fc = pd.read_csv(COV / "PCBT_FULL_COVARIANCE.csv")
    fc = fc[fc.region == "combined"]
    scan = []
    sims = {}
    for stage in ("observed", "matched"):
        pts = pc[(pc.stage == stage) & (pc.support_status == "VALID")].sort_values(["rank", "pt_low"])
        keys = [(int(a), float(b)) for a, b in zip(pts["rank"], pts.pt_low)]
        r = pts.residual_pct.to_numpy(float)
        f = fc[fc.stage == stage]
        V = np.zeros((len(keys), len(keys)))
        look = {(int(a), float(b), int(c), float(d)): v for a, b, c, d, v in
                zip(f.rank_i, f.pt_i_low, f.rank_j, f.pt_j_low, f.covariance_pct2)}
        for i, ki in enumerate(keys):
            for j, kj in enumerate(keys):
                V[i, j] = look[(ki[0], ki[1], kj[0], kj[1])]
        assert np.allclose(V, V.T, atol=1e-12)
        assert np.allclose(np.sqrt(np.diag(V)), pts.error_pct.to_numpy(float), rtol=1e-6)
        ranks = sorted({k[0] for k in keys})
        idx = {rk: [i for i, k in enumerate(keys) if k[0] == rk] for rk in ranks}
        wp = dict(zip(pts["rank"].astype(int), pts.working_point))
        glob = gls_constant(r, V)
        for rk in ranks:
            ii = idx[rk]
            s = gls_constant(r[ii], V[np.ix_(ii, ii)])
            scan.append(dict(stage=stage, rank=rk, working_point=wp[rk], n_pt=len(ii),
                             mu_pct=s["mu"], mu_err_pct=s["mu_err"], z=s["z"], p_local=s["p_mu"],
                             chi2_zero=s["chi_zero"], p_zero=s["p_zero"]))
        scan.append(dict(stage=stage, rank=0, working_point="all supported points",
                         n_pt=len(r), chi2_zero=glob["chi_zero"], p_zero=glob["p_zero"]))
        # null simulation of the minimum local offset p-value over supported PCBT intervals
        L = np.linalg.cholesky(V)
        n_sim = 400000
        draws = RNG.standard_normal((n_sim, len(r))) @ L.T
        zs = np.empty((n_sim, len(ranks)))
        for c, rk in enumerate(ranks):
            ii = idx[rk]
            Vk = V[np.ix_(ii, ii)]
            Vi = np.linalg.inv(Vk)
            one = np.ones(len(ii))
            w = Vi @ one / (one @ Vi @ one)
            zs[:, c] = (draws[:, ii] @ w) * math.sqrt(float(one @ Vi @ one))
        sims[stage] = (ranks, zs)
    scan = pd.DataFrame(scan)
    # trials-aware p for the 90-85 matched offset and for the strongest matched interval
    out_trials = []
    for stage in ("observed", "matched"):
        ranks, zs = sims[stage]
        local = scan[(scan.stage == stage) & (scan["rank"] > 0)].set_index("rank")
        zobs = np.array([local.loc[rk, "z"] for rk in ranks])
        strongest = float(np.max(np.abs(zobs)))
        p_strongest = float(np.mean(np.max(np.abs(zs), axis=1) >= strongest))
        out_trials.append(dict(stage=stage, n_intervals=len(ranks), max_abs_z_observed=strongest,
                               working_point_of_max=local.loc[ranks[int(np.argmax(np.abs(zobs)))], "working_point"],
                               p_trials_max_abs_z=p_strongest))
        # specifically the light 90-85 interval: probability that ANY interval is as extreme
        if 2 in ranks:
            z85 = abs(local.loc[2, "z"])
            out_trials.append(dict(stage=stage, n_intervals=len(ranks), max_abs_z_observed=z85,
                                   working_point_of_max="90–85 (pre-identified interval)",
                                   p_trials_max_abs_z=float(np.mean(np.max(np.abs(zs), axis=1) >= z85))))
    scan.to_csv(OUT / "COVARIANCE_AUDIT_PCBT_SCAN.csv", index=False)
    pd.DataFrame(out_trials).to_csv(OUT / "COVARIANCE_AUDIT_TRIALS.csv", index=False)

    # ---- D: observed variance split ttbar/Zll and implied e-mu correlation -------------------
    sf = pd.read_csv(COV / "TRUTH_SF_90_85.csv")
    sf = sf[(sf.association == "inclusive")]
    split = []
    for region_pop in ("tt_e_blep", "tt_mu_wprobe", "tt_combined"):
        for lo in PT:
            t = sf[(sf.probe_population == region_pop) & (sf.pt_low == lo)]
            z = sf[(sf.probe_population == "zll_leading") & (sf.pt_low == lo)]
            if t.empty or z.empty:
                continue
            st, et = float(t.truth_sf_PhPy8_over_Sherpa.iloc[0]), float(t.truth_sf_error.iloc[0])
            sz, ez = float(z.truth_sf_PhPy8_over_Sherpa.iloc[0]), float(z.truth_sf_error.iloc[0])
            vt, vz = (et / sz) ** 2, (st * ez / sz ** 2) ** 2
            split.append(dict(probe_population=region_pop, pt_low=lo, sf_tt=st, sf_tt_err=et,
                              sf_zll=sz, sf_zll_err=ez, var_tt_share=vt / (vt + vz),
                              var_zll_share=vz / (vt + vz), residual_pct=100 * (st / sz - 1),
                              residual_err_pct=100 * math.sqrt(vt + vz)))
    split = pd.DataFrame(split)
    # e/mu correlation induced by the shared Zll reference (observed, per pT bin)
    corr = []
    for lo in PT:
        e = split[(split.probe_population == "tt_e_blep") & (split.pt_low == lo)]
        m = split[(split.probe_population == "tt_mu_wprobe") & (split.pt_low == lo)]
        if e.empty or m.empty:
            continue
        e, m = e.iloc[0], m.iloc[0]
        cov = (e.sf_tt * m.sf_tt * (e.sf_zll_err) ** 2 / e.sf_zll ** 4) * 1e4
        corr.append(dict(pt_low=lo, corr_e_mu_via_shared_zll=cov / (e.residual_err_pct * m.residual_err_pct)))
    split.to_csv(OUT / "COVARIANCE_AUDIT_VARIANCE_SPLIT.csv", index=False)
    pd.DataFrame(corr).to_csv(OUT / "COVARIANCE_AUDIT_EMU_SHARED_ZLL.csv", index=False)

    # ---- E: fixed-association coherent offsets (controlled PhPy8/Sherpa for both topologies) ----
    fx = pd.read_csv(COV / "TOPOLOGY_RESIDUALS_90_85.csv")
    fxc = pd.read_csv(COV / "TOPOLOGY_RESIDUAL_COVARIANCE_90_85.csv")
    v12fx = pd.read_csv(CAMPAIGN / "plots/final_v12/TABLES/TOPOLOGY_FIXED_ASSOCIATION_PT.csv")
    v12fx = v12fx[(v12fx.working_point == "90–85") & (v12fx.truth_flavour == "light")]
    fixed = []
    for region in REGIONS:
        for assoc in ("inclusive", "quark-associated", "gluon-associated"):
            sup = v12fx[(v12fx.region == region) & (v12fx.association == assoc)].set_index("pt_low").support_status
            pts = [lo for lo in PT if sup.get(lo) == "VALID"]
            if len(pts) < 2:
                continue
            f = fx[(fx.region == region) & (fx.association == assoc)].set_index("pt_low")
            c = fxc[(fxc.region == region) & (fxc.association == assoc)]
            r = np.array([f.loc[lo, "topology_residual_pct"] for lo in pts])
            V = np.array([[c[(c.pt_i_low == a) & (c.pt_j_low == b)].covariance_pct2.iloc[0] for b in pts]
                          for a in pts])
            assert np.allclose(np.sqrt(np.diag(V)), [f.loc[lo, "topology_residual_error_pct"] for lo in pts], rtol=1e-6)
            # the v12 table must carry the same central values
            v12r = v12fx[(v12fx.region == region) & (v12fx.association == assoc)].set_index("pt_low")
            assert np.allclose(r, [v12r.loc[lo, "topology_residual_pct"] for lo in pts], rtol=1e-6, atol=1e-9)
            s = gls_constant(r, V)
            fixed.append(dict(region=region, association=assoc, supported_pt_bins=";".join(f"{p:g}" for p in pts),
                              n_pt=len(pts), chi2_zero=s["chi_zero"], p_zero=s["p_zero"], mu_pct=s["mu"],
                              mu_err_pct=s["mu_err"], z=s["z"], p_mu=s["p_mu"],
                              chi2_const=s["chi_const"], p_const=s["p_const"]))
    fixed = pd.DataFrame(fixed)
    fixed.to_csv(OUT / "COVARIANCE_AUDIT_FIXED_ASSOCIATION_90_85.csv", index=False)

    pd.set_option("display.width", 220)
    print("\nFixed-association coherent offsets, light 90-85 (full covariance)")
    print(fixed.round(4).to_string(index=False))
    print(audit[["region", "stage", "n_pt", "chi2_full", "p_zero_full", "p_zero_diag", "mu_full",
                 "mu_err_full", "p_mu_full", "mu_diag", "mu_err_diag", "max_abs_offdiag_correlation"]]
          .round(4).to_string(index=False))
    print("\nPCBT scan (combined)")
    print(scan.round(4).to_string(index=False))
    print("\nTrials-aware")
    print(pd.DataFrame(out_trials).round(4).to_string(index=False))
    print("\nObserved variance split")
    print(split.round(3).to_string(index=False))
    print("\nimplied e-mu correlation via shared Zll")
    print(pd.DataFrame(corr).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
